//! Reading gemBS bedMethyl files (`*_cpg.bed.gz`, `*_chg.bed.gz`, `*_chh.bed.gz`).
//!
//! One line per cytosine, 14 tab-separated columns, after a one-line `track` header
//! (the Python scripts skip the first line unconditionally, and so do we):
//!
//! ```text
//! chr1  10009  10010  "EB101215"  1  +  10009  10010  0,255,0  1  0  CCC  SCC  3
//! 0     1      2      3           4  5  6      7      8        9  10 11   12   13
//! ```
//!
//! Only chr (0), start (1), end (2), strand (5), coverage (9) and methylation
//! percentage (10) are used. Lines are parsed in place from a reused buffer: nothing
//! is allocated per line.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::num::NonZero;
use std::path::Path;

use anyhow::{Context, Result, bail};

/// One parsed line. Borrowed from the reader's line buffer.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Record<'a> {
    pub chr: &'a [u8],
    pub start: u32,
    pub end: u32,
    /// Raw bytes of the start, end and coverage fields, for verbatim output.
    pub start_raw: &'a [u8],
    pub end_raw: &'a [u8],
    pub strand: &'a [u8],
    pub coverage_raw: &'a [u8],
    pub level: Level,
}

/// Methylation level as a fraction, computed exactly as Polars does it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Level {
    /// Integer percentage 0..=100 (every line gemBS writes): index into the tables.
    Pct(u8),
    /// Anything else, already scaled.
    Other(f32),
}

/// `pl.col("methylation_level") / 100` on a Float32 column. Polars divides a float
/// column by a scalar by multiplying with its reciprocal, in f32: 5 / 100 gives
/// 0.049999997, not 0.05. The released `_methylc.bed.gz` files carry these values.
#[inline]
pub fn scale(pct: f32) -> f32 {
    pct * (1.0f32 / 100.0f32)
}

impl Level {
    #[inline]
    pub fn value(self) -> f32 {
        match self {
            Level::Pct(p) => PCT_VALUES[p as usize],
            Level::Other(v) => v,
        }
    }
}

/// `scale(p)` for p in 0..=100.
pub static PCT_VALUES: std::sync::LazyLock<[f32; 101]> =
    std::sync::LazyLock::new(|| std::array::from_fn(|p| scale(p as f32)));

/// Opens a bedMethyl file: BGZF (what gemBS writes) is decompressed on `workers`
/// threads; plain gzip and uncompressed text are read single-threaded.
pub fn open(path: &Path, workers: usize) -> Result<Box<dyn BufRead + Send>> {
    let mut f = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut magic = [0u8; 16];
    let n = read_up_to(&mut f, &mut magic)?;
    drop(f);
    let f = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    const CAP: usize = 4 << 20;
    let is_gzip = n >= 2 && magic[0] == 0x1f && magic[1] == 0x8b;
    // BGZF: gzip with FEXTRA and a "BC" subfield first.
    let is_bgzf = is_gzip && n >= 14 && magic[3] & 4 != 0 && &magic[12..14] == b"BC";
    Ok(if is_bgzf {
        let w = NonZero::new(workers.max(1)).unwrap();
        Box::new(BufReader::with_capacity(
            CAP,
            noodles_bgzf::io::MultithreadedReader::with_worker_count(w, f),
        ))
    } else if is_gzip {
        Box::new(BufReader::with_capacity(
            CAP,
            flate2::read::MultiGzDecoder::new(BufReader::with_capacity(CAP, f)),
        ))
    } else {
        Box::new(BufReader::with_capacity(CAP, f))
    })
}

fn read_up_to(r: &mut impl Read, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..])? {
            0 => break,
            k => n += k,
        }
    }
    Ok(n)
}

/// Streams [`Record`]s out of a reader, skipping the first line.
pub struct Reader<R> {
    inner: R,
    buf: Vec<u8>,
    /// 1-based number of the line in `buf`.
    pub line_no: u64,
    skipped_header: bool,
}

impl<R: BufRead> Reader<R> {
    pub fn new(inner: R) -> Self {
        Reader { inner, buf: Vec::with_capacity(256), line_no: 0, skipped_header: false }
    }

    /// The next record, or `None` at end of input.
    pub fn next_record(&mut self) -> Result<Option<Record<'_>>> {
        if !self.skipped_header {
            self.skipped_header = true;
            self.buf.clear();
            if self.inner.read_until(b'\n', &mut self.buf)? == 0 {
                return Ok(None);
            }
            self.line_no += 1;
        }
        let len = loop {
            self.buf.clear();
            if self.inner.read_until(b'\n', &mut self.buf)? == 0 {
                return Ok(None);
            }
            self.line_no += 1;
            let mut len = self.buf.len();
            if self.buf[..len].ends_with(b"\n") {
                len -= 1;
            }
            if self.buf[..len].ends_with(b"\r") {
                len -= 1;
            }
            if len > 0 {
                break len; // Polars skips blank lines too
            }
        };
        let line_no = self.line_no;
        let line = &self.buf[..len];
        parse_line(line)
            .map(Some)
            .with_context(|| format!("line {line_no}: {:?}", String::from_utf8_lossy(line)))
    }
}

/// Parses one bedMethyl line (without its newline).
pub fn parse_line(line: &[u8]) -> Result<Record<'_>> {
    let mut fields: [&[u8]; 11] = [&[]; 11];
    let mut n = 0;
    let mut pos = 0;
    for tab in memchr::memchr_iter(b'\t', line) {
        if n == 11 {
            break;
        }
        fields[n] = &line[pos..tab];
        n += 1;
        pos = tab + 1;
    }
    if n < 11 {
        // field 10 may be the last one on the line
        if n == 10 {
            fields[10] = &line[pos..];
            n = 11;
        } else {
            bail!("expected at least 11 tab-separated fields, found {}", n + 1);
        }
    }
    debug_assert_eq!(n, 11);
    let start = parse_u32(fields[1]).context("start")?;
    let end = parse_u32(fields[2]).context("end")?;
    parse_u32(fields[9]).context("coverage")?;
    Ok(Record {
        chr: fields[0],
        start,
        end,
        start_raw: fields[1],
        end_raw: fields[2],
        strand: fields[5],
        coverage_raw: fields[9],
        level: parse_level(fields[10]).context("methylation level")?,
    })
}

#[inline]
pub fn parse_u32(s: &[u8]) -> Result<u32> {
    if s.is_empty() || s.len() > 10 {
        bail!("not an unsigned integer: {:?}", String::from_utf8_lossy(s));
    }
    let mut v: u64 = 0;
    for &c in s {
        if !c.is_ascii_digit() {
            bail!("not an unsigned integer: {:?}", String::from_utf8_lossy(s));
        }
        v = v * 10 + (c - b'0') as u64;
    }
    u32::try_from(v).map_err(|_| anyhow::anyhow!("out of range for u32: {v}"))
}

#[inline]
fn parse_level(s: &[u8]) -> Result<Level> {
    // Fast path: "0".."100".
    if !s.is_empty() && s.len() <= 3 && s.iter().all(u8::is_ascii_digit) {
        let v = s.iter().fold(0u32, |a, &c| a * 10 + (c - b'0') as u32);
        if v <= 100 {
            return Ok(Level::Pct(v as u8));
        }
    }
    let t = std::str::from_utf8(s)?;
    let v: f32 = t.parse().with_context(|| format!("not a number: {t:?}"))?;
    Ok(Level::Other(scale(v)))
}

/// Checks that records arrive grouped by chromosome with non-decreasing starts,
/// and (if `byte_order`) with chromosomes in byte order, as gemBS writes them.
#[derive(Default)]
pub struct OrderCheck {
    cur: Vec<u8>,
    last_start: u32,
    seen: std::collections::HashSet<Vec<u8>>,
}

impl OrderCheck {
    /// Returns true when `chr` starts a new chromosome.
    pub fn check(&mut self, chr: &[u8], start: u32, byte_order: bool) -> Result<bool> {
        if chr == self.cur.as_slice() && !self.cur.is_empty() {
            if start < self.last_start {
                bail!(
                    "input is not sorted: {} {} comes after {}",
                    String::from_utf8_lossy(chr),
                    start,
                    self.last_start
                );
            }
            self.last_start = start;
            return Ok(false);
        }
        if self.seen.contains(chr) {
            bail!(
                "input is not sorted: chromosome {} appears in more than one block",
                String::from_utf8_lossy(chr)
            );
        }
        if byte_order && !self.cur.is_empty() && chr < self.cur.as_slice() {
            bail!(
                "input is not sorted: chromosome {} comes after {}",
                String::from_utf8_lossy(chr),
                String::from_utf8_lossy(&self.cur)
            );
        }
        if !self.cur.is_empty() {
            self.seen.insert(std::mem::take(&mut self.cur));
        }
        self.cur.extend_from_slice(chr);
        self.last_start = start;
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_gembs_line() {
        let l = b"chr1\t10009\t10010\t\"EB101215\"\t1\t+\t10009\t10010\t0,255,0\t1\t92\tCCC\tSCC\t3";
        let r = parse_line(l).unwrap();
        assert_eq!(r.chr, b"chr1");
        assert_eq!((r.start, r.end), (10009, 10010));
        assert_eq!(r.strand, b"+");
        assert_eq!(r.coverage_raw, b"1");
        assert_eq!(r.level, Level::Pct(92));
    }

    #[test]
    fn level_matches_polars_reciprocal_multiply() {
        // Seen in the released EB100624 methylc file.
        assert_eq!(ryu::Buffer::new().format(Level::Pct(5).value()), "0.049999997");
        assert_eq!(ryu::Buffer::new().format(Level::Pct(0).value()), "0.0");
        assert_eq!(ryu::Buffer::new().format(Level::Pct(100).value()), "1.0");
        assert_eq!(ryu::Buffer::new().format(Level::Pct(1).value()), "0.01");
        assert_eq!(Level::Other(scale(92.0)).value(), Level::Pct(92).value());
    }

    /// Every level string in the released EB100624 `_methylc.bed.gz` (written by
    /// get_methylc.py / Polars), for 0..=100 %.
    const POLARS_LEVELS: &str = "0.0 0.01 0.02 0.03 0.04 0.049999997 0.06 0.07 0.08 0.089999996 0.099999994 0.11 0.12 0.13 0.14 0.14999999 0.16 0.17 0.17999999 0.19 0.19999999 0.21 0.22 0.22999999 0.24 0.25 0.26 0.26999998 0.28 0.29 0.29999998 0.31 0.32 0.32999998 0.34 0.35 0.35999998 0.37 0.38 0.39 0.39999998 0.41 0.42 0.42999998 0.44 0.45 0.45999998 0.47 0.48 0.48999998 0.5 0.51 0.52 0.53 0.53999996 0.55 0.56 0.57 0.58 0.59 0.59999996 0.61 0.62 0.63 0.64 0.65 0.65999997 0.66999996 0.68 0.69 0.7 0.71 0.71999997 0.72999996 0.74 0.75 0.76 0.77 0.78 0.78999996 0.79999995 0.81 0.82 0.83 0.84 0.84999996 0.85999995 0.87 0.88 0.89 0.9 0.90999997 0.91999996 0.93 0.94 0.95 0.96 0.96999997 0.97999996 0.98999995 1.0";

    #[test]
    fn all_101_levels_match_released_file() {
        let want: Vec<&str> = POLARS_LEVELS.split(' ').collect();
        assert_eq!(want.len(), 101);
        for p in 0..=100u8 {
            assert_eq!(ryu::Buffer::new().format(Level::Pct(p).value()), want[p as usize], "{p} %");
        }
    }

    #[test]
    fn non_integer_level() {
        let l = b"c\t1\t2\tn\t1\t-\t1\t2\t0\t3\t33.5\tA\tB\t1";
        assert_eq!(parse_line(l).unwrap().level, Level::Other(scale(33.5)));
    }

    #[test]
    fn rejects_short_and_bad_lines() {
        assert!(parse_line(b"chr1\t1\t2").is_err());
        assert!(parse_line(b"chr1\tx\t2\tn\t1\t+\t1\t2\t0\t1\t5").is_err());
    }

    #[test]
    fn order_check() {
        let mut o = OrderCheck::default();
        assert!(o.check(b"chr1", 5, true).unwrap());
        assert!(!o.check(b"chr1", 9, true).unwrap());
        assert!(o.check(b"chr10", 1, true).unwrap());
        assert!(o.check(b"chr1", 20, false).is_err()); // reappears
        let mut o = OrderCheck::default();
        o.check(b"chr2", 5, true).unwrap();
        assert!(o.check(b"chr2", 4, true).is_err());
        assert!(o.check(b"chr1", 4, true).is_err());
    }
}
