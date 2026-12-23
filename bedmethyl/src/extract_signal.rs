//! `extract-signal`: bedMethyl → six strand-specific bigWigs (replaces extract_signal.py).
//!
//! The Python script read each whole file into Polars once per strand (6 full loads of
//! up to ~1e9 rows; ~400 GB peak), wrote a bedGraph, sorted it and ran
//! bedGraphToBigWig. Here each input is read once, decompressed on several threads,
//! and its lines go straight to two streaming bigWig writers (+ and -). The input is
//! already sorted (gemBS writes it in chromosome blocks with ascending starts), which
//! is checked as we go. Memory stays in the low hundreds of MB; the bigWig writers'
//! temporary data goes to $TMPDIR (the job's local NVMe on the blades).
//!
//! Same values as before: level/100 in f32, rows with strand exactly "+" or "-".
//! Same failure behaviour: every output is attempted, `.continue` is touched, and the
//! exit status is 1 if any output failed. An empty strand gives a 0-byte file.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::thread;

use anyhow::{Context, Result, anyhow, bail};
use bigtools::beddata::BedParserStreamingIterator;
use bigtools::InputSortType;
use bigtools::{BigWigWrite, Value};
use crossbeam_channel::{Receiver, Sender, bounded};

use crate::bedmethyl::{self, OrderCheck, Reader};
use crate::{error, info, warn};

pub struct Args {
    /// CHG, CHH, CpG (the order of the Python script's --bed-gz).
    pub bed_gz: [PathBuf; 3],
    pub chromsizes: PathBuf,
    pub output_dir: PathBuf,
    pub barcode: String,
    pub threads: usize,
}

/// Chromosome name shared by every value of a batch.
#[derive(Clone, Debug)]
struct Chrom(Arc<str>);

impl From<Chrom> for String {
    fn from(c: Chrom) -> String {
        c.0.to_string()
    }
}

impl<'a> PartialEq<&'a str> for Chrom {
    fn eq(&self, other: &&'a str) -> bool {
        &*self.0 == *other
    }
}

struct Batch {
    chrom: Chrom,
    vals: Vec<Value>,
}

const BATCH: usize = 16 * 1024;

pub fn read_chromsizes(path: &Path) -> Result<HashMap<String, u32>> {
    let text =
        std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut m = HashMap::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.trim_end();
        if line.is_empty() {
            continue;
        }
        let mut it = line.split_whitespace();
        let (Some(name), Some(size)) = (it.next(), it.next()) else {
            bail!("{}:{}: expected <chrom> <size>", path.display(), i + 1);
        };
        let size: u32 =
            size.parse().with_context(|| format!("{}:{}: bad size", path.display(), i + 1))?;
        m.insert(name.to_string(), size);
    }
    Ok(m)
}

/// One output: a strand of one input file.
struct Output {
    strand: u8,
    path: PathBuf,
}

/// Runs the whole step; returns the process exit code.
pub fn run(args: &Args) -> Result<i32> {
    std::fs::create_dir_all(&args.output_dir)
        .with_context(|| format!("creating {}", args.output_dir.display()))?;
    let chromsizes = Arc::new(read_chromsizes(&args.chromsizes)?);
    let out = |name: &str| args.output_dir.join(format!("{}_{name}.bw", args.barcode));
    let [chg, chh, cpg] = &args.bed_gz;
    let jobs: Vec<(PathBuf, [Output; 2])> = vec![
        (cpg.clone(), [Output { strand: b'-', path: out("cpg_neg") }, Output { strand: b'+', path: out("cpg_pos") }]),
        (chg.clone(), [Output { strand: b'+', path: out("chg_pos") }, Output { strand: b'-', path: out("chg_neg") }]),
        (chh.clone(), [Output { strand: b'+', path: out("chh_pos") }, Output { strand: b'-', path: out("chh_neg") }]),
    ];
    let total = jobs.len() * 2;
    info!("Processing {total} BigWig files with {} threads", args.threads);

    // The three inputs run side by side; CHH is by far the largest, so it sets the pace.
    let handles: Vec<_> = jobs
        .into_iter()
        .map(|(input, outputs)| {
            let chromsizes = Arc::clone(&chromsizes);
            let threads = args.threads;
            thread::spawn(move || {
                let paths: Vec<PathBuf> = outputs.iter().map(|o| o.path.clone()).collect();
                (paths, process_file(&input, outputs, chromsizes, threads))
            })
        })
        .collect();

    let mut ok = 0;
    for h in handles {
        let (paths, results) = h.join().map_err(|_| anyhow!("worker thread panicked"))?;
        for (path, r) in paths.iter().zip(results) {
            match r {
                Ok(()) => {
                    ok += 1;
                    info!("Completed: {}", path.display());
                }
                Err(e) => error!("Failed: {}: {e:#}", path.display()),
            }
        }
    }

    std::fs::File::create(args.output_dir.join(".continue"))?;
    info!("Processing complete: {ok}/{total} files processed successfully");
    if ok != total {
        error!("Some files failed to process");
        Ok(1)
    } else {
        info!("All files processed successfully");
        Ok(0)
    }
}

fn tmp_path(p: &Path) -> PathBuf {
    let mut s = p.as_os_str().to_owned();
    s.push(".tmp");
    PathBuf::from(s)
}

/// Reads `input` once and writes both strands. One result per output.
fn process_file(
    input: &Path,
    outputs: [Output; 2],
    chromsizes: Arc<HashMap<String, u32>>,
    threads: usize,
) -> Vec<Result<()>> {
    info!("Processing {} -> {} and {}", input.display(), outputs[0].path.display(), outputs[1].path.display());
    let writer_threads = (threads / 2).max(1);
    let mut senders = Vec::new();
    let mut writers = Vec::new();
    for o in &outputs {
        let (tx, rx) = bounded::<Batch>(32);
        senders.push(tx);
        let tmp = tmp_path(&o.path);
        let cs = (*chromsizes).clone();
        writers.push(thread::spawn(move || write_bigwig(rx, &tmp, cs, writer_threads)));
    }
    let read = read_split(input, &outputs, &senders, threads);
    drop(senders); // lets the writers finish
    let written: Vec<Result<()>> = writers
        .into_iter()
        .map(|h| h.join().unwrap_or_else(|_| Err(anyhow!("bigWig writer panicked"))))
        .collect();

    let counts = match read {
        Ok(c) => c,
        Err(e) => {
            for o in &outputs {
                let _ = std::fs::remove_file(tmp_path(&o.path));
            }
            let msg = format!("{e:#}");
            return outputs.iter().map(|_| Err(anyhow!("reading {}: {msg}", input.display()))).collect();
        }
    };
    outputs
        .iter()
        .zip(written)
        .zip(counts)
        .map(|((o, w), n)| {
            let tmp = tmp_path(&o.path);
            if n == 0 {
                let _ = std::fs::remove_file(&tmp);
                warn!("No {} strand data found in {}", o.strand as char, input.display());
                std::fs::File::create(&o.path)?;
                return Ok(());
            }
            if let Err(e) = w {
                let _ = std::fs::remove_file(&tmp);
                return Err(e);
            }
            std::fs::rename(&tmp, &o.path)
                .with_context(|| format!("renaming {} into place", tmp.display()))?;
            info!("Successfully created {} ({n} values)", o.path.display());
            Ok(())
        })
        .collect()
}

/// Parses `input` and sends each line to the writer of its strand. Returns the number
/// of values per output.
fn read_split(input: &Path, outputs: &[Output; 2], senders: &[Sender<Batch>], threads: usize) -> Result<[u64; 2]> {
    let mut rd = Reader::new(bedmethyl::open(input, threads)?);
    let mut order = OrderCheck::default();
    let mut counts = [0u64; 2];
    let mut chrom = Chrom(Arc::from(""));
    let mut bufs: [Vec<Value>; 2] = [Vec::with_capacity(BATCH), Vec::with_capacity(BATCH)];
    let send = |i: usize, chrom: &Chrom, buf: &mut Vec<Value>| -> Result<()> {
        if !buf.is_empty() {
            let vals = std::mem::replace(buf, Vec::with_capacity(BATCH));
            senders[i]
                .send(Batch { chrom: chrom.clone(), vals })
                .map_err(|_| anyhow!("bigWig writer for {} stopped early", outputs[i].path.display()))?;
        }
        Ok(())
    };
    while let Some(r) = rd.next_record()? {
        if order.check(r.chr, r.start, false)? {
            for i in 0..2 {
                send(i, &chrom, &mut bufs[i])?;
            }
            chrom = Chrom(Arc::from(std::str::from_utf8(r.chr).context("chromosome name")?));
        }
        let strand = match r.strand {
            [s] => *s,
            _ => continue,
        };
        for i in 0..2 {
            if outputs[i].strand == strand {
                bufs[i].push(Value { start: r.start, end: r.end, value: r.level.value() });
                counts[i] += 1;
                if bufs[i].len() == BATCH {
                    send(i, &chrom, &mut bufs[i])?;
                }
            }
        }
    }
    for i in 0..2 {
        send(i, &chrom, &mut bufs[i])?;
    }
    info!("Read {} lines from {}", rd.line_no, input.display());
    Ok(counts)
}

fn write_bigwig(rx: Receiver<Batch>, out: &Path, chromsizes: HashMap<String, u32>, threads: usize) -> Result<()> {
    let iter = rx.into_iter().flat_map(|b| {
        let c = b.chrom;
        b.vals.into_iter().map(move |v| (c.clone(), v))
    });
    // Chromosome blocks in file order; only starts must ascend within a block.
    let vals = BedParserStreamingIterator::wrap_infallible_iter(iter, true);
    let runtime = tokio::runtime::Builder::new_multi_thread()
        .worker_threads(threads)
        .build()
        .context("starting the bigWig runtime")?;
    let mut w = BigWigWrite::create_file(out, chromsizes)
        .with_context(|| format!("creating {}", out.display()))?;
    w.options.input_sort_type = InputSortType::START;
    w.write(vals, runtime).map_err(|e| anyhow!("writing {}: {e}", out.display()))
}
