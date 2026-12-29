//! End-to-end runs of the binary on small BAMs built here byte by byte.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

use bigtools::BigWigRead;

const BIN: &str = env!("CARGO_BIN_EXE_bamcov");

/// (ref_id, pos, flag, cigar)
type Rec = (i32, i32, u16, &'static str);

fn cigar_ops(s: &str) -> Vec<u32> {
    let mut v = Vec::new();
    let mut n = 0u32;
    for c in s.chars() {
        if let Some(d) = c.to_digit(10) {
            n = n * 10 + d;
        } else {
            v.push((n << 4) | "MIDNSHP=X".find(c).unwrap() as u32);
            n = 0;
        }
    }
    v
}

fn write_bam(path: &Path, refs: &[(&str, u32)], recs: &[Rec]) {
    let f = std::fs::File::create(path).unwrap();
    let mut w = noodles_bgzf::io::Writer::new(f);
    let text = b"@HD\tVN:1.6\tSO:coordinate\n";
    w.write_all(b"BAM\x01").unwrap();
    w.write_all(&(text.len() as i32).to_le_bytes()).unwrap();
    w.write_all(text).unwrap();
    w.write_all(&(refs.len() as i32).to_le_bytes()).unwrap();
    for (name, len) in refs {
        w.write_all(&((name.len() + 1) as i32).to_le_bytes()).unwrap();
        w.write_all(name.as_bytes()).unwrap();
        w.write_all(&[0]).unwrap();
        w.write_all(&(*len as i32).to_le_bytes()).unwrap();
    }
    for (i, &(rid, pos, flag, cig)) in recs.iter().enumerate() {
        let ops = cigar_ops(cig);
        let qlen: u32 = ops.iter().filter(|&&o| matches!(o & 0xf, 0 | 1 | 4 | 7 | 8)).map(|o| o >> 4).sum();
        let name = format!("r{i}\0");
        let mut b = Vec::new();
        b.extend(rid.to_le_bytes());
        b.extend(pos.to_le_bytes());
        b.push(name.len() as u8);
        b.push(60); // mapq
        b.extend(0u16.to_le_bytes()); // bin (not used)
        b.extend((ops.len() as u16).to_le_bytes());
        b.extend(flag.to_le_bytes());
        b.extend(qlen.to_le_bytes());
        b.extend((-1i32).to_le_bytes());
        b.extend((-1i32).to_le_bytes());
        b.extend(0i32.to_le_bytes());
        b.extend(name.as_bytes());
        for o in &ops {
            b.extend(o.to_le_bytes());
        }
        b.extend(vec![0x11u8; qlen.div_ceil(2) as usize]); // seq
        b.extend(vec![30u8; qlen as usize]); // qual
        w.write_all(&(b.len() as u32).to_le_bytes()).unwrap();
        w.write_all(&b).unwrap();
    }
    w.finish().unwrap();
}

struct Run {
    dir: tempfile::TempDir,
    status: std::process::ExitStatus,
    stdout: String,
}
impl Run {
    fn p(&self, n: &str) -> PathBuf {
        self.dir.path().join(n)
    }
    fn read(&self, n: &str) -> String {
        std::fs::read_to_string(self.p(n)).unwrap()
    }
}

fn run(refs: &[(&str, u32)], sizes: &str, recs: &[Rec], bedgraphs: bool) -> Run {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    write_bam(&d.join("in.bam"), refs, recs);
    std::fs::write(d.join("chrom.sizes"), sizes).unwrap();
    std::fs::create_dir(d.join("tmp")).unwrap();
    let mut c = Command::new(BIN);
    c.arg("get-coverage")
        .arg("--bam").arg(d.join("in.bam"))
        .arg("--chromsizes").arg(d.join("chrom.sizes"))
        .arg("--bigwigs").arg(d.join("out/neg.bw")).arg(d.join("out/pos.bw"))
        .arg("--threads").arg("3")
        .env("TMPDIR", d.join("tmp"));
    if bedgraphs {
        c.arg("--bedgraphs").arg(d.join("out/neg.bg")).arg(d.join("out/pos.bg"));
    } else {
        c.arg("--no-bedgraphs");
    }
    let o = c.output().unwrap();
    Run { status: o.status, stdout: String::from_utf8_lossy(&o.stdout).into_owned(), dir }
}

const REFS: &[(&str, u32)] = &[("chr2", 1000), ("chr1", 300), ("chrM", 50)];
const SIZES: &str = "chr1\t300\nchr2\t1000\nchrM\t50\nchrUn\t10\n";

fn recs() -> Vec<Rec> {
    vec![
        // chr2 (BAM order, not name order)
        (0, 10, 0, "10M"),          // + 10-20
        (0, 12, 0, "5M3D5M"),       // + 12-17, 20-25 (D not covered)
        (0, 15, 16, "10M"),         // - 15-25
        (0, 15, 0x4 | 0x10, "10M"), // unmapped flag: skipped though placed
        (0, 18, 16, "2S4M100N4M"),  // - 18-126 (N covered, no -split)
        (0, 990, 0, "20M"),         // + 990-1000, clipped at the chromosome end
        // chr1
        (1, 0, 0, "5M"),
        (1, 0, 256, "5M"),          // secondary: counted, as bedtools does
        (1, 3, 1024, "4M2I4M"),     // duplicate: counted; I covers nothing
        // chrM: minus only
        (2, 5, 16, "10="),
        // unplaced unmapped at the end
        (-1, -1, 4, ""),
    ]
}

#[test]
fn bedgraphs_and_bigwigs_match_bedtools_semantics() {
    let r = run(REFS, SIZES, &recs(), true);
    assert!(r.status.success(), "{}", r.stdout);
    // + strand. chr2: 10-20 and 12-17,20-25 -> 17-20 (first read) and 20-25 (second block)
    // merge into one depth-1 run; 990-1010 is clipped to 1000. chr1: primary + secondary 0-5,
    // duplicate 3-11 (4M2I4M: the insertion covers nothing).
    assert_eq!(
        r.read("out/pos.bg"),
        "chr2\t10\t12\t1\nchr2\t12\t17\t2\nchr2\t17\t25\t1\nchr2\t990\t1000\t1\n\
         chr1\t0\t3\t2\nchr1\t3\t5\t3\nchr1\t5\t11\t1\n"
    );
    // - strand. chr2: 15-25 and 2S4M100N4M at 18 -> 18-126 (the N gap is covered).
    assert_eq!(
        r.read("out/neg.bg"),
        "chr2\t15\t18\t1\nchr2\t18\t25\t2\nchr2\t25\t126\t1\nchrM\t5\t15\t1\n"
    );
    // The bigWigs hold exactly the bedGraph values.
    for (bw, bg) in [("out/pos.bw", "out/pos.bg"), ("out/neg.bw", "out/neg.bg")] {
        let mut rd = BigWigRead::open_file(r.p(bw)).unwrap();
        let mut got = String::new();
        for c in ["chr2", "chr1", "chrM"] {
            // Like bedGraphToBigWig, only chromosomes with data are listed.
            let Some(len) = rd.chroms().iter().find(|x| x.name == c).map(|x| x.length) else { continue };
            for v in rd.get_interval(c, 0, len).unwrap() {
                let v = v.unwrap();
                got += &format!("{c}\t{}\t{}\t{}\n", v.start, v.end, v.value as u32);
            }
        }
        assert_eq!(got, r.read(bg), "{bw}");
    }
    // Nothing left behind in $TMPDIR, no partial files next to the outputs.
    assert_eq!(std::fs::read_dir(r.p("tmp")).unwrap().count(), 0);
    let names: Vec<String> = std::fs::read_dir(r.p("out")).unwrap().map(|e| e.unwrap().file_name().into_string().unwrap()).collect();
    assert!(names.iter().all(|n| !n.starts_with('.')), "{names:?}");
}

#[test]
fn no_bedgraphs_gives_byte_identical_bigwigs() {
    let with = run(REFS, SIZES, &recs(), true);
    let without = run(REFS, SIZES, &recs(), false);
    assert!(with.status.success(), "{}", with.stdout);
    assert!(without.status.success(), "{}", without.stdout);
    for bw in ["out/neg.bw", "out/pos.bw"] {
        assert_eq!(std::fs::read(with.p(bw)).unwrap(), std::fs::read(without.p(bw)).unwrap(), "{bw}");
    }
    let names: Vec<String> = std::fs::read_dir(without.p("out")).unwrap().map(|e| e.unwrap().file_name().into_string().unwrap()).collect();
    assert_eq!(names.len(), 2, "{names:?}");
    assert_eq!(std::fs::read_dir(without.p("tmp")).unwrap().count(), 0);
}

fn bare(args: &[&str]) -> std::process::Output {
    Command::new(BIN).arg("get-coverage").args(["--bam", "x.bam", "--chromsizes", "x.sizes", "--bigwigs", "n.bw", "p.bw"]).args(args).output().unwrap()
}

#[test]
fn bedgraph_choice_is_required() {
    // Neither: refused, so dropping the bedGraphs is never an accident.
    let o = bare(&[]);
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("--no-bedgraphs"));
    // Both: refused.
    let o = bare(&["--no-bedgraphs", "--bedgraphs", "n.bg", "p.bg"]);
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("cannot be used with"));
}

#[test]
fn unsorted_bam_fails_without_outputs() {
    let mut v = recs();
    v.swap(0, 2); // pos 15 before pos 10
    let r = run(REFS, SIZES, &v, true);
    assert!(!r.status.success());
    assert!(r.stdout.contains("not coordinate-sorted"), "{}", r.stdout);
    assert!(!r.p("out/pos.bw").exists());
    assert_eq!(std::fs::read_dir(r.p("tmp")).unwrap().count(), 0);
}

#[test]
fn revisited_chromosome_fails() {
    let mut v = recs();
    v.insert(9, (0, 500, 0, "5M")); // chr2 again after chr1
    let r = run(REFS, SIZES, &v, true);
    assert!(!r.status.success());
    assert!(r.stdout.contains("appears again"), "{}", r.stdout);
}

#[test]
fn chromosome_missing_from_chromsizes_fails() {
    let r = run(REFS, "chr2\t1000\nchr1\t300\n", &recs(), true);
    assert!(!r.status.success());
    assert!(r.stdout.contains("chrM has reads but is not in"), "{}", r.stdout);
}

#[test]
fn chromsizes_shorter_than_header_fails() {
    let r = run(REFS, "chr1\t300\nchr2\t995\nchrM\t50\n", &recs(), true);
    assert!(!r.status.success());
    assert!(r.stdout.contains("goes past the chromosome size 995"), "{}", r.stdout);
}
