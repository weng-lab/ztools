//! `get-methylc`: merge the CHH, CHG and CpG bedMethyl files into one sorted,
//! bgzipped, tabix-indexed `<barcode>_methylc.bed.gz` (replaces get_methylc.py).
//!
//! The Python script loaded all three files (~1.2e9 rows), concatenated and sorted them
//! in memory (~300 GB), wrote a 25 GB uncompressed bed to the shared filesystem, then
//! bgzipped it there. Each input is already sorted by chromosome (byte order) and
//! start, so a streaming 3-way merge gives the same order: memory stays small and the
//! output is compressed as it is written.
//!
//! Output lines are byte-identical to the Polars `write_csv` output:
//! `chr  start  end  TYPE  level  strand  coverage`, level printed as the shortest f32
//! representation (`0.0`, `0.049999997`, `1.0`). On equal (chr, start) the order is
//! CHH, CHG, CG, the concat order (Polars' sort did not promise one).

use std::fs::File;
use std::io::{BufWriter, Write};
use std::num::NonZero;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::Arc;
use std::thread;

use anyhow::{Context, Result, anyhow, bail};
use crossbeam_channel::{Receiver, bounded};

use crate::bedmethyl::{self, Level, OrderCheck, PCT_VALUES, Reader};
use crate::info;

pub struct Args {
    pub barcode: String,
    pub chh: PathBuf,
    pub chg: PathBuf,
    pub cpg: PathBuf,
    pub threads: usize,
    pub outdir: PathBuf,
    /// Run `tabix` on the result (as the Python script did).
    pub tabix: bool,
}

#[derive(Clone, Copy)]
struct Rec {
    start: u32,
    end: u32,
    coverage: u32,
    level: Level,
    strand: [u8; 2],
    strand_len: u8,
}

struct Batch {
    chr: Arc<str>,
    recs: Vec<Rec>,
}

const BATCH: usize = 16 * 1024;
const TYPES: [&str; 3] = ["CHH", "CHG", "CG"];

fn spawn_reader(path: PathBuf, workers: usize) -> (Receiver<Batch>, thread::JoinHandle<Result<u64>>) {
    let (tx, rx) = bounded::<Batch>(64);
    let h = thread::spawn(move || -> Result<u64> {
        let mut rd = Reader::new(bedmethyl::open(&path, workers)?);
        let mut order = OrderCheck::default();
        let mut chr: Arc<str> = Arc::from("");
        let mut recs = Vec::with_capacity(BATCH);
        let mut n = 0u64;
        let ctx = || format!("reading {}", path.display());
        while let Some(r) = rd.next_record().with_context(ctx)? {
            if order.check(r.chr, r.start, true).with_context(ctx)? {
                if !recs.is_empty() {
                    let full = std::mem::replace(&mut recs, Vec::with_capacity(BATCH));
                    if tx.send(Batch { chr: chr.clone(), recs: full }).is_err() {
                        return Ok(n); // the merge stopped; its error is reported there
                    }
                }
                chr = Arc::from(std::str::from_utf8(r.chr).context("chromosome name")?);
            }
            if r.strand.len() > 2 {
                bail!("{}: unexpected strand {:?}", path.display(), String::from_utf8_lossy(r.strand));
            }
            let mut strand = [0u8; 2];
            strand[..r.strand.len()].copy_from_slice(r.strand);
            recs.push(Rec {
                start: r.start,
                end: r.end,
                coverage: bedmethyl::parse_u32(r.coverage_raw)?,
                level: r.level,
                strand,
                strand_len: r.strand.len() as u8,
            });
            n += 1;
            if recs.len() == BATCH {
                let full = std::mem::replace(&mut recs, Vec::with_capacity(BATCH));
                if tx.send(Batch { chr: chr.clone(), recs: full }).is_err() {
                    return Ok(n);
                }
            }
        }
        if !recs.is_empty() {
            let _ = tx.send(Batch { chr, recs });
        }
        Ok(n)
    });
    (rx, h)
}

/// Head of one input stream during the merge.
struct Head {
    rx: Receiver<Batch>,
    chr: Arc<str>,
    recs: Vec<Rec>,
    i: usize,
}

impl Head {
    /// Moves to the next record; false at end of stream.
    fn advance(&mut self) -> bool {
        self.i += 1;
        while self.i >= self.recs.len() {
            match self.rx.recv() {
                Ok(b) => {
                    self.chr = b.chr;
                    self.recs = b.recs;
                    self.i = 0;
                }
                Err(_) => return false,
            }
        }
        true
    }
    fn rec(&self) -> &Rec {
        &self.recs[self.i]
    }
}

/// Formats one output line into `out`.
fn format_line(out: &mut Vec<u8>, chr: &str, ty: &str, r: &Rec, pct_strs: &[String; 101], ib: &mut itoa::Buffer, fb: &mut ryu::Buffer) {
    out.extend_from_slice(chr.as_bytes());
    out.push(b'\t');
    out.extend_from_slice(ib.format(r.start).as_bytes());
    out.push(b'\t');
    out.extend_from_slice(ib.format(r.end).as_bytes());
    out.push(b'\t');
    out.extend_from_slice(ty.as_bytes());
    out.push(b'\t');
    match r.level {
        Level::Pct(p) => out.extend_from_slice(pct_strs[p as usize].as_bytes()),
        Level::Other(v) => out.extend_from_slice(fb.format(v).as_bytes()),
    }
    out.push(b'\t');
    out.extend_from_slice(&r.strand[..r.strand_len as usize]);
    out.push(b'\t');
    out.extend_from_slice(ib.format(r.coverage).as_bytes());
    out.push(b'\n');
}

/// Merges the three inputs into `out`; returns the number of lines written.
pub fn merge_into(inputs: [&Path; 3], out: &mut impl Write, read_workers: usize) -> Result<u64> {
    let mut readers = Vec::new();
    let mut heads: Vec<Option<Head>> = Vec::new();
    for p in inputs {
        let (rx, h) = spawn_reader(p.to_path_buf(), read_workers);
        readers.push(h);
        let mut head = Head { rx, chr: Arc::from(""), recs: Vec::new(), i: 0 };
        heads.push(if head_first(&mut head) { Some(head) } else { None });
    }

    let pct_strs: [String; 101] = std::array::from_fn(|p| ryu::Buffer::new().format(PCT_VALUES[p]).to_string());
    let mut ib = itoa::Buffer::new();
    let mut fb = ryu::Buffer::new();
    let mut line = Vec::with_capacity(256);
    let mut n = 0u64;
    let merge = (|| -> Result<()> {
        loop {
            // Smallest (chr, start); ties go to the earlier input.
            let mut best: Option<usize> = None;
            for k in 0..3 {
                let Some(h) = &heads[k] else { continue };
                best = match best {
                    None => Some(k),
                    Some(b) => {
                        let hb = heads[b].as_ref().unwrap();
                        let ord = h.chr.as_bytes().cmp(hb.chr.as_bytes()).then(h.rec().start.cmp(&hb.rec().start));
                        if ord.is_lt() { Some(k) } else { Some(b) }
                    }
                };
            }
            let Some(k) = best else { return Ok(()) };
            let h = heads[k].as_mut().unwrap();
            line.clear();
            format_line(&mut line, &h.chr, TYPES[k], h.rec(), &pct_strs, &mut ib, &mut fb);
            out.write_all(&line)?;
            n += 1;
            if !h.advance() {
                heads[k] = None;
            }
        }
    })();
    drop(heads); // unblocks readers if the merge failed
    let mut first_err = merge.err();
    for (h, p) in readers.into_iter().zip(inputs) {
        match h.join() {
            Ok(Ok(c)) => info!("Read {c} records from {}", p.display()),
            Ok(Err(e)) => {
                first_err.get_or_insert(e);
            }
            Err(_) => {
                first_err.get_or_insert(anyhow!("reader for {} panicked", p.display()));
            }
        }
    }
    match first_err {
        Some(e) => Err(e),
        None => Ok(n),
    }
}

fn head_first(h: &mut Head) -> bool {
    loop {
        match h.rx.recv() {
            Ok(b) if b.recs.is_empty() => continue,
            Ok(b) => {
                h.chr = b.chr;
                h.recs = b.recs;
                h.i = 0;
                return true;
            }
            Err(_) => return false,
        }
    }
}

pub fn run(args: &Args) -> Result<()> {
    std::fs::create_dir_all(&args.outdir).with_context(|| format!("creating {}", args.outdir.display()))?;
    let final_path = args.outdir.join(format!("{}_methylc.bed.gz", args.barcode));
    let mut tmp = final_path.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = PathBuf::from(tmp);

    let file = File::create(&tmp).with_context(|| format!("creating {}", tmp.display()))?;
    let workers = NonZero::new(args.threads.max(1)).unwrap();
    let mut bgzf = noodles_bgzf::io::MultithreadedWriter::with_worker_count(workers, BufWriter::with_capacity(4 << 20, file));
    let result = {
        let mut w = BufWriter::with_capacity(4 << 20, &mut bgzf);
        let r = merge_into([&args.chh, &args.chg, &args.cpg], &mut w, (args.threads / 3).max(1));
        r.and_then(|n| w.flush().map(|_| n).map_err(Into::into))
    };
    let n = match result.and_then(|n| {
        bgzf.finish()?.into_inner().map_err(|e| e.into_error())?.sync_all()?;
        Ok(n)
    }) {
        Ok(n) => n,
        Err(e) => {
            let _ = std::fs::remove_file(&tmp);
            return Err(e);
        }
    };
    std::fs::rename(&tmp, &final_path).with_context(|| format!("renaming {} into place", tmp.display()))?;
    info!("Wrote methylc file: {} ({n} lines)", final_path.display());

    if args.tabix {
        let st = Command::new("tabix")
            .args(["-f", "-@", &args.threads.to_string(), "-p", "bed"])
            .arg(&final_path)
            .status()
            .context("running tabix")?;
        if !st.success() {
            bail!("tabix failed on {}: {st}", final_path.display());
        }
        info!("bgzipped and indexed methylc file");
    }
    info!("Finished");
    Ok(())
}
