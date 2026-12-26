//! `get-coverage`: one coordinate-sorted BAM -> per-strand depth as bigWig (and bedGraph).
//!
//! Replaces, in wgbs-smk's `get_coverage` rule,
//!   parallel -j 2 bedtools genomecov -ibam BAM -bg -strand {-,+} > {neg,pos}.bg
//!   parallel -j 2 bedGraphToBigWig {neg,pos}.bg chromsizes {neg,pos}.bw
//! which read the whole BAM twice from CephFS, single-threaded, and wrote two large bedGraphs
//! back to CephFS only to read them again. Here the BAM is read once (BGZF decompressed on
//! several threads), both strands are swept at the same time, and the bigWigs are written as
//! the depth comes out. Every output is built in $TMPDIR (on the blades the job's private
//! /tmp on local NVMe) and only copied next to its final name and renamed when complete, so a
//! failed or killed job never leaves a half-written file under the output name.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::thread;
use std::time::Instant;

use anyhow::{Context, Result, anyhow, bail};
use bigtools::beddata::BedParserStreamingIterator;
use bigtools::{BigWigWrite, InputSortType, Value};
use crossbeam_channel::{Receiver, Sender, bounded};

use crate::bam::{self, FLAG_REVERSE, FLAG_UNMAPPED};
use crate::sweep::{Sweep, blocks};
use crate::{info, warn};

pub struct Args {
    pub bam: PathBuf,
    pub chromsizes: PathBuf,
    /// [neg, pos], as the rule lists them.
    pub bedgraphs: Option<[PathBuf; 2]>,
    pub bigwigs: [PathBuf; 2],
    pub threads: usize,
    /// Write depths >= 1e6 as exact integers instead of bedtools' 6-significant-digit form.
    pub exact: bool,
}

const STRANDS: [&str; 2] = ["-", "+"];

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

/// One strand's outputs while the sweep runs.
struct Out {
    exact: bool,
    bg: Option<BufWriter<File>>,
    tx: Option<Sender<Batch>>,
    vals: Vec<Value>,
    intervals: u64,
    bases: u64,
}

impl Out {
    fn write(&mut self, chrom: &Chrom, size: u32, a: u32, b: u32, d: u32) -> Result<()> {
        if b > size {
            // bedGraphToBigWig's check: the chromsizes file is shorter than the BAM header says.
            bail!("{}:{a}-{b} goes past the chromosome size {size} in the chromsizes file", chrom.0);
        }
        if let Some(w) = self.bg.as_mut() {
            let mut ib = itoa::Buffer::new();
            w.write_all(chrom.0.as_bytes())?;
            w.write_all(b"\t")?;
            w.write_all(ib.format(a).as_bytes())?;
            w.write_all(b"\t")?;
            w.write_all(ib.format(b).as_bytes())?;
            w.write_all(b"\t")?;
            if d < 1_000_000 || self.exact {
                w.write_all(ib.format(d).as_bytes())?;
            } else {
                w.write_all(bedtools_g(d).0.as_bytes())?;
            }
            w.write_all(b"\n")?;
        }
        // bedGraphToBigWig reads the printed number back, so its bigWig holds the rounded value.
        let value = if d < 1_000_000 || self.exact { d as f32 } else { bedtools_g(d).1 as f32 };
        self.vals.push(Value { start: a, end: b, value });
        self.intervals += 1;
        self.bases += (b - a) as u64;
        if self.vals.len() == BATCH {
            self.flush(chrom)?;
        }
        Ok(())
    }

    fn flush(&mut self, chrom: &Chrom) -> Result<()> {
        if self.vals.is_empty() {
            return Ok(());
        }
        let vals = std::mem::replace(&mut self.vals, Vec::with_capacity(BATCH));
        self.tx
            .as_ref()
            .unwrap()
            .send(Batch { chrom: chrom.clone(), vals })
            .map_err(|_| anyhow!("the bigWig writer stopped (see the error above)"))
    }
}

/// How bedtools genomecov prints a depth: a C++ `double` through an ostream with the default
/// precision, i.e. printf `%.6g`. Below 1e6 that is the plain integer; from 1e6 on it is six
/// significant digits in scientific form (15159509 -> "1.51595e+07"), rounded half to even
/// (the integer is exact in a double, so ties are real ties). Returns the text and its value.
pub fn bedtools_g(d: u32) -> (String, f64) {
    if d < 1_000_000 {
        return (d.to_string(), d as f64);
    }
    let mut n = d.ilog10() + 1; // digits, >= 7
    let scale = 10u64.pow(n - 6);
    let (mut q, r) = (d as u64 / scale, d as u64 % scale);
    if r * 2 > scale || (r * 2 == scale && q % 2 == 1) {
        q += 1;
    }
    if q == 1_000_000 {
        q = 100_000;
        n += 1;
    }
    let digits = q.to_string(); // six digits
    let frac = digits[1..].trim_end_matches('0');
    let mant = if frac.is_empty() { digits[..1].to_string() } else { format!("{}.{}", &digits[..1], frac) };
    let e = n - 1;
    (format!("{mant}e+{e:02}"), q as f64 * 10f64.powi(e as i32 - 5))
}

pub fn read_chromsizes(path: &Path) -> Result<HashMap<String, u32>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let mut m = HashMap::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.trim_end();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut f = line.split_whitespace();
        let (Some(name), Some(size)) = (f.next(), f.next()) else {
            bail!("{}:{}: expected 'name<TAB>size'", path.display(), i + 1);
        };
        let size: u32 = size.parse().with_context(|| format!("{}:{}: size", path.display(), i + 1))?;
        m.insert(name.to_string(), size);
    }
    Ok(m)
}

/// A private directory under $TMPDIR, removed when dropped.
struct Stage(PathBuf);
impl Drop for Stage {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

pub fn run(a: &Args) -> Result<()> {
    let t0 = Instant::now();
    let sizes = read_chromsizes(&a.chromsizes)?;
    let tmp = std::env::temp_dir();
    let stage = Stage(tmp.join(format!("bamcov.{}", std::process::id())));
    fs::create_dir_all(&stage.0).with_context(|| format!("creating {}", stage.0.display()))?;
    info!("bamcov {}: {} -> {} threads, staging in {}", env!("CARGO_PKG_VERSION"), a.bam.display(), a.threads, stage.0.display());

    // Threads: BGZF decompression gets most of them; each bigWig writer gets a small runtime
    // (it compresses its data blocks in parallel); the sweep itself is one thread.
    let bw_threads = (a.threads / 4).max(1);
    let workers = a.threads.saturating_sub(1).max(1);

    let staged_bw: Vec<PathBuf> = (0..2).map(|i| stage.0.join(format!("{i}.bw"))).collect();
    let staged_bg: Vec<PathBuf> = (0..2).map(|i| stage.0.join(format!("{i}.bg"))).collect();

    let mut outs = Vec::new();
    let mut writers = Vec::new();
    for i in 0..2 {
        let (tx, rx) = bounded::<Batch>(64);
        let path = staged_bw[i].clone();
        let sz = sizes.clone();
        writers.push(thread::spawn(move || write_bigwig(rx, &path, sz, bw_threads)));
        let bg = match &a.bedgraphs {
            Some(_) => Some(BufWriter::with_capacity(
                1 << 20,
                File::create(&staged_bg[i]).with_context(|| format!("creating {}", staged_bg[i].display()))?,
            )),
            None => None,
        };
        outs.push(Out { exact: a.exact, bg, tx: Some(tx), vals: Vec::with_capacity(BATCH), intervals: 0, bases: 0 });
    }

    let sweep_result = sweep(a, &sizes, workers, &mut outs);
    // Close the channels so the writers finish, whatever happened in the sweep.
    for o in outs.iter_mut() {
        o.tx = None;
    }
    let mut bw_err = None;
    for (i, h) in writers.into_iter().enumerate() {
        match h.join() {
            Ok(Ok(())) => {}
            Ok(Err(e)) => bw_err = Some(e.context(format!("bigWig {}", STRANDS[i]))),
            Err(_) => bw_err = Some(anyhow!("bigWig writer {} panicked", STRANDS[i])),
        }
    }
    let (records, used) = sweep_result?;
    if let Some(e) = bw_err {
        return Err(e);
    }
    for o in outs.iter_mut() {
        if let Some(w) = o.bg.take() {
            w.into_inner().map_err(|e| e.into_error()).context("writing a bedGraph")?.sync_all()?;
        }
    }
    let t_sweep = t0.elapsed().as_secs_f64();
    for i in 0..2 {
        info!("strand {}: {} intervals, {} covered bases", STRANDS[i], outs[i].intervals, outs[i].bases);
        if outs[i].intervals == 0 {
            warn!("strand {} has no coverage", STRANDS[i]);
        }
    }
    info!("{records} records ({used} counted) in {t_sweep:.0} s");

    // Install: copy next to the final name, then rename (atomic on the same filesystem).
    let mut pairs: Vec<(PathBuf, PathBuf)> = (0..2).map(|i| (staged_bw[i].clone(), a.bigwigs[i].clone())).collect();
    if let Some(bg) = &a.bedgraphs {
        pairs.extend((0..2).map(|i| (staged_bg[i].clone(), bg[i].clone())));
    }
    for (from, to) in &pairs {
        install(from, to)?;
    }
    info!("done in {:.0} s; {}", t0.elapsed().as_secs_f64(), usage());
    Ok(())
}

/// Peak memory and CPU time of this process (Linux), for the log.
fn usage() -> String {
    let status = fs::read_to_string("/proc/self/status").unwrap_or_default();
    let hwm = status.lines().find(|l| l.starts_with("VmHWM:")).and_then(|l| l.split_whitespace().nth(1)).and_then(|k| k.parse::<u64>().ok());
    let stat = fs::read_to_string("/proc/self/stat").unwrap_or_default();
    // utime and stime are fields 14 and 15; the command name (field 2) may contain spaces.
    let cpu = stat.rsplit_once(')').map(|(_, r)| r.split_whitespace().collect::<Vec<_>>()).and_then(|f| {
        let u: f64 = f.get(11)?.parse().ok()?;
        let s: f64 = f.get(12)?.parse().ok()?;
        Some((u + s) / 100.0)
    });
    format!(
        "peak memory {}, CPU time {}",
        hwm.map(|k| format!("{:.0} MB", k as f64 / 1024.0)).unwrap_or("?".into()),
        cpu.map(|c| format!("{c:.0} s")).unwrap_or("?".into())
    )
}

/// The sweep over the BAM. Returns (records read, records counted).
fn sweep(a: &Args, sizes: &HashMap<String, u32>, workers: usize, outs: &mut [Out]) -> Result<(u64, u64)> {
    let (header, mut rd) = bam::open(&a.bam, workers)?;
    info!("{} reference sequences in the BAM header", header.refs.len());
    let chroms: Vec<Chrom> = header.refs.iter().map(|(n, _)| Chrom(Arc::from(n.as_str()))).collect();

    let mut sweeps = [Sweep::new(), Sweep::new()];
    let mut cur_ref: i32 = -1;
    let mut last_pos: i32 = -1;
    let mut done = vec![false; header.refs.len()];
    let mut used = 0u64;
    let mut blk = Vec::with_capacity(8);
    let mut size = 0u32;

    // Finishing a chromosome: drain both sweeps, then hand its last values to the writers.
    let finish = |r: i32, size: u32, sweeps: &mut [Sweep; 2], outs: &mut [Out]| -> Result<()> {
        let c = &chroms[r as usize];
        for i in 0..2 {
            let mut err = Ok(());
            let o = &mut outs[i];
            sweeps[i].finish(&mut |x, y, d| {
                if err.is_ok() {
                    err = o.write(c, size, x, y, d);
                }
            });
            err?;
            o.flush(c)?;
        }
        Ok(())
    };

    while let Some(rec) = rd.next_record()? {
        if rec.flag & FLAG_UNMAPPED != 0 || rec.ref_id < 0 {
            continue;
        }
        if rec.n_cigar_ops() == 2 {
            let ops: Vec<_> = rec.cigar().collect();
            if ops[0].0 == 4 && ops[0].1 == rec.l_seq && ops[1].0 == 3 {
                bail!("record {} keeps its CIGAR in a CG tag (over 65535 operations): not supported", rec.index);
            }
        }
        if rec.ref_id != cur_ref {
            if (rec.ref_id as usize) >= header.refs.len() {
                bail!("record {} refers to reference {} of {}", rec.index, rec.ref_id, header.refs.len());
            }
            if cur_ref >= 0 {
                finish(cur_ref, size, &mut sweeps, outs)?;
                done[cur_ref as usize] = true;
            }
            if done[rec.ref_id as usize] {
                bail!("the BAM is not coordinate-sorted: {} appears again at record {}", chroms[rec.ref_id as usize].0, rec.index);
            }
            cur_ref = rec.ref_id;
            last_pos = -1;
            let (name, hlen) = &header.refs[cur_ref as usize];
            // Depth is clipped to the BAM header's length (as bedtools does); the chromsizes
            // file only has to cover what gets written (as bedGraphToBigWig checks).
            size = sizes.get(name).copied().unwrap_or(0);
            for s in sweeps.iter_mut() {
                s.start_chrom(*hlen);
            }
        }
        if rec.pos < last_pos {
            bail!("the BAM is not coordinate-sorted: {}:{} after {} (record {})", chroms[cur_ref as usize].0, rec.pos + 1, last_pos + 1, rec.index);
        }
        last_pos = rec.pos;
        if rec.pos < 0 {
            continue;
        }
        blocks(rec.pos as u32, rec.cigar(), &mut blk);
        if blk.is_empty() {
            continue;
        }
        used += 1;
        let i = if rec.flag & FLAG_REVERSE != 0 { 0 } else { 1 };
        let c = &chroms[cur_ref as usize];
        let o = &mut outs[i];
        let mut err = Ok(());
        if size == 0 && !sizes.contains_key(&*c.0) {
            bail!("{} has reads but is not in {}", c.0, a.chromsizes.display());
        }
        sweeps[i].add(rec.pos as u32, &blk, &mut |x, y, d| {
            if err.is_ok() {
                err = o.write(c, size, x, y, d);
            }
        });
        err?;
    }
    if cur_ref >= 0 {
        finish(cur_ref, size, &mut sweeps, outs)?;
    }
    Ok((rd.records, used))
}

fn write_bigwig(rx: Receiver<Batch>, out: &Path, chromsizes: HashMap<String, u32>, threads: usize) -> Result<()> {
    let iter = rx.into_iter().flat_map(|b| {
        let c = b.chrom;
        b.vals.into_iter().map(move |v| (c.clone(), v))
    });
    // Chromosomes in BAM order (not necessarily sorted by name); starts ascend within each.
    let vals = BedParserStreamingIterator::wrap_infallible_iter(iter, true);
    let runtime = tokio::runtime::Builder::new_multi_thread()
        .worker_threads(threads)
        .build()
        .context("starting the bigWig runtime")?;
    let mut w = BigWigWrite::create_file(out, chromsizes).with_context(|| format!("creating {}", out.display()))?;
    w.options.input_sort_type = InputSortType::START;
    w.write(vals, runtime).map_err(|e| anyhow!("writing {}: {e}", out.display()))
}

/// Copies `from` to a hidden name in the target directory, then renames it into place.
fn install(from: &Path, to: &Path) -> Result<()> {
    let dir = to.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
    fs::create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
    let name = to.file_name().context("output path has no file name")?.to_string_lossy();
    let part = dir.join(format!(".{name}.part.{}", std::process::id()));
    let r = (|| -> Result<()> {
        fs::copy(from, &part).with_context(|| format!("copying to {}", part.display()))?;
        File::open(&part)?.sync_all()?;
        fs::rename(&part, to).with_context(|| format!("renaming to {}", to.display()))?;
        Ok(())
    })();
    if r.is_err() {
        let _ = fs::remove_file(&part);
    }
    r?;
    info!("wrote {} ({} MB)", to.display(), fs::metadata(to)?.len() / 1_000_000);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::bedtools_g;

    #[test]
    fn matches_printf_g() {
        // Values seen in the pipeline's own bedGraphs (EB100997), plus edges.
        for (d, t, v) in [
            (999_999u32, "999999", 999_999f64),
            (1_000_000, "1e+06", 1e6),
            (2_025_278, "2.02528e+06", 2_025_280.0),
            (2_025_315, "2.02532e+06", 2_025_320.0), // tie, odd -> up
            (2_025_325, "2.02532e+06", 2_025_320.0), // tie, even -> stays
            (15_159_509, "1.51595e+07", 15_159_500.0),
            (1_150_456, "1.15046e+06", 1_150_460.0),
            (9_999_995, "1e+07", 1e7),               // rounds into the next decade
            (1_500_000, "1.5e+06", 1.5e6),
            (u32::MAX, "4.29497e+09", 4_294_970_000.0),
        ] {
            assert_eq!(bedtools_g(d), (t.to_string(), v), "{d}");
        }
    }
}
