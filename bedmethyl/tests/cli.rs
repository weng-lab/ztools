//! End-to-end runs of the binary on small synthetic gemBS-style inputs.

use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

use bigtools::BigWigRead;

const BIN: &str = env!("CARGO_BIN_EXE_bedmethyl");

/// (chr, start, strand, pct, coverage)
type Row = (&'static str, u32, char, u32, u32);

fn write_bgzf(path: &Path, rows: &[Row]) {
    let f = std::fs::File::create(path).unwrap();
    let mut w = noodles_bgzf::io::Writer::new(f);
    writeln!(w, "track name = \"X\" description=\"X\" visibility=2 itemRgb=\"On\"").unwrap();
    for &(chr, s, strand, pct, cov) in rows {
        writeln!(w, "{chr}\t{s}\t{}\t\"X\"\t{cov}\t{strand}\t{s}\t{}\t0,255,0\t{cov}\t{pct}\tCCC\tSCC\t3", s + 1, s + 1).unwrap();
    }
    w.finish().unwrap();
}

// Byte order: chr1 < chr10 < chr1_KI270706v1_random < chr2
fn cpg() -> Vec<Row> {
    vec![
        ("chr1", 100, '+', 92, 10), ("chr1", 101, '-', 5, 3), ("chr1", 200, '+', 100, 7), ("chr1", 201, '-', 0, 2),
        ("chr10", 50, '+', 33, 9), ("chr10", 51, '-', 66, 9),
        ("chr1_KI270706v1_random", 10, '+', 50, 1),
        ("chr2", 5, '+', 1, 1), ("chr2", 6, '-', 99, 4),
    ]
}
fn chg() -> Vec<Row> {
    vec![("chr1", 102, '+', 20, 4), ("chr1", 150, '-', 30, 5), ("chr10", 10, '-', 45, 2), ("chr2", 1, '+', 70, 8)]
}
fn chh() -> Vec<Row> {
    // + strand only: chh_neg must come out as an empty file
    vec![("chr1", 103, '+', 7, 3), ("chr1", 104, '+', 8, 3), ("chr1_KI270706v1_random", 3, '+', 9, 1), ("chr2", 2, '+', 10, 2)]
}

fn level(pct: u32) -> f32 {
    pct as f32 * (1.0f32 / 100.0f32)
}

struct Fixture {
    dir: tempfile::TempDir,
}

impl Fixture {
    fn new(chg_rows: &[Row]) -> Self {
        let dir = tempfile::tempdir().unwrap();
        write_bgzf(&dir.path().join("S_cpg.bed.gz"), &cpg());
        write_bgzf(&dir.path().join("S_chg.bed.gz"), chg_rows);
        write_bgzf(&dir.path().join("S_chh.bed.gz"), &chh());
        std::fs::write(
            dir.path().join("chromsizes.tsv"),
            "chr1\t1000\nchr10\t1000\nchr1_KI270706v1_random\t500\nchr2\t1000\n",
        )
        .unwrap();
        Fixture { dir }
    }
    fn p(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }
    fn extract_signal(&self) -> std::process::Output {
        Command::new(BIN)
            .arg("extract-signal")
            .arg("--bed-gz").args([self.p("S_chg.bed.gz"), self.p("S_chh.bed.gz"), self.p("S_cpg.bed.gz")])
            .arg("--chromsizes").arg(self.p("chromsizes.tsv"))
            .arg("--output-dir").arg(self.p("out"))
            .args(["--barcode", "S", "--threads", "3"])
            .arg("--log-file").arg(self.p("log/extract.log"))
            .env("TMPDIR", self.dir.path())
            .output()
            .unwrap()
    }
}

fn read_bw(path: &Path) -> Vec<(String, u32, u32, f32)> {
    let mut bw = BigWigRead::open_file(path).unwrap();
    let chroms: Vec<(String, u32)> = bw.chroms().iter().map(|c| (c.name.clone(), c.length)).collect();
    let mut out = Vec::new();
    for (name, len) in chroms {
        for v in bw.get_interval(&name, 0, len).unwrap() {
            let v = v.unwrap();
            out.push((name.clone(), v.start, v.end, v.value));
        }
    }
    out.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
    out
}

fn expected(rows: &[Row], strand: char) -> Vec<(String, u32, u32, f32)> {
    let mut v: Vec<_> = rows
        .iter()
        .filter(|r| r.2 == strand)
        .map(|&(c, s, _, p, _)| (c.to_string(), s, s + 1, level(p)))
        .collect();
    v.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
    v
}

#[test]
fn extract_signal_writes_six_bigwigs() {
    let fx = Fixture::new(&chg());
    let out = fx.extract_signal();
    let log = std::fs::read_to_string(fx.p("log/extract.log")).unwrap();
    assert!(out.status.success(), "stderr: {}\nlog: {log}", String::from_utf8_lossy(&out.stderr));
    assert!(fx.p("out/.continue").exists());
    for (name, rows, strand) in [
        ("cpg_pos", cpg(), '+'), ("cpg_neg", cpg(), '-'),
        ("chg_pos", chg(), '+'), ("chg_neg", chg(), '-'),
        ("chh_pos", chh(), '+'),
    ] {
        let got = read_bw(&fx.p(&format!("out/S_{name}.bw")));
        assert_eq!(got, expected(&rows, strand), "{name}");
    }
    assert_eq!(std::fs::metadata(fx.p("out/S_chh_neg.bw")).unwrap().len(), 0, "empty strand gives a 0-byte file");
    assert!(log.contains("Processing complete: 6/6 files processed successfully"), "{log}");
    assert!(!std::fs::read_dir(fx.p("out")).unwrap().any(|e| e.unwrap().file_name().to_string_lossy().ends_with(".tmp")));
}

#[test]
fn extract_signal_unsorted_input_fails_only_that_file() {
    let mut bad = chg();
    bad.swap(0, 1); // chr1 150 before chr1 102
    let fx = Fixture::new(&bad);
    let out = fx.extract_signal();
    assert_eq!(out.status.code(), Some(1));
    assert!(fx.p("out/.continue").exists(), ".continue is touched even on failure, as before");
    assert!(!fx.p("out/S_chg_pos.bw").exists() && !fx.p("out/S_chg_neg.bw").exists());
    assert!(fx.p("out/S_cpg_pos.bw").exists() && fx.p("out/S_chh_pos.bw").exists());
    let log = std::fs::read_to_string(fx.p("log/extract.log")).unwrap();
    assert!(log.contains("not sorted"), "{log}");
    assert!(log.contains("4/6"), "{log}");
}

fn expected_methylc() -> String {
    let mut rows: Vec<(&str, u32, &str, u32, char, u32, usize)> = Vec::new();
    for (k, (ty, rs)) in [("CHH", chh()), ("CHG", chg()), ("CG", cpg())].into_iter().enumerate() {
        for (c, s, st, p, cov) in rs {
            rows.push((c, s, ty, p, st, cov, k));
        }
    }
    rows.sort_by(|a, b| a.0.as_bytes().cmp(b.0.as_bytes()).then(a.1.cmp(&b.1)).then(a.6.cmp(&b.6)));
    rows.iter()
        .map(|&(c, s, ty, p, st, cov, _)| format!("{c}\t{s}\t{}\t{ty}\t{}\t{st}\t{cov}\n", s + 1, ryu::Buffer::new().format(level(p))))
        .collect()
}

#[test]
fn get_methylc_merges_in_polars_order() {
    let fx = Fixture::new(&chg());
    let out = Command::new(BIN)
        .arg("get-methylc")
        .args(["--barcode", "S", "--threads", "2", "--no-tabix"])
        .arg("--chh").arg(fx.p("S_chh.bed.gz"))
        .arg("--chg").arg(fx.p("S_chg.bed.gz"))
        .arg("--cpg").arg(fx.p("S_cpg.bed.gz"))
        .arg("--chromsizes").arg(fx.p("chromsizes.tsv"))
        .arg("--outdir").arg(fx.p("m"))
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let f = std::fs::File::open(fx.p("m/S_methylc.bed.gz")).unwrap();
    let mut text = String::new();
    noodles_bgzf::io::Reader::new(f).read_to_string(&mut text).unwrap();
    assert_eq!(text, expected_methylc());
    assert!(text.starts_with("chr1\t100\t101\tCG\t0.91999996\t+\t10\n"));
    assert!(text.contains("CG\t0.049999997\t-\t3\n"));
}

#[test]
fn get_methylc_unsorted_input_fails_without_output() {
    let mut bad = chg();
    bad.swap(1, 2); // chr10 before chr1 150
    let fx = Fixture::new(&bad);
    let out = Command::new(BIN)
        .arg("get-methylc")
        .args(["--barcode", "S", "--no-tabix"])
        .arg("--chh").arg(fx.p("S_chh.bed.gz"))
        .arg("--chg").arg(fx.p("S_chg.bed.gz"))
        .arg("--cpg").arg(fx.p("S_cpg.bed.gz"))
        .arg("--outdir").arg(fx.p("m"))
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stdout).contains("not sorted"));
    assert!(!fx.p("m/S_methylc.bed.gz").exists());
    assert!(!fx.p("m/S_methylc.bed.gz.tmp").exists());
}
