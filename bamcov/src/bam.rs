//! A minimal BAM reader: header (reference names and lengths) and, per record, only what a
//! coverage sweep needs (reference id, position, flag, CIGAR). BGZF is decompressed on
//! several threads; the record layout is the SAM/BAM spec's (section 4.2).

use std::fs::File;
use std::io::{self, BufReader, Read};
use std::num::NonZero;
use std::path::Path;

use anyhow::{Context, Result, bail};

pub const FLAG_UNMAPPED: u16 = 0x4;
pub const FLAG_REVERSE: u16 = 0x10;

pub struct Header {
    /// (name, length) in BAM order; a record's ref_id indexes this.
    pub refs: Vec<(String, u32)>,
}

pub struct Record<'a> {
    pub ref_id: i32,
    pub pos: i32,
    pub flag: u16,
    pub l_seq: u32,
    /// 1-based record number, for messages.
    pub index: u64,
    cigar: &'a [u8],
}

/// One CIGAR operation: (op code 0-8 = MIDNSHP=X, length).
impl Record<'_> {
    pub fn cigar(&self) -> impl Iterator<Item = (u8, u32)> + '_ {
        self.cigar.chunks_exact(4).map(|c| {
            let v = u32::from_le_bytes([c[0], c[1], c[2], c[3]]);
            ((v & 0xf) as u8, v >> 4)
        })
    }
    pub fn n_cigar_ops(&self) -> usize {
        self.cigar.len() / 4
    }
}

pub struct Reader<R: Read> {
    r: R,
    buf: Vec<u8>,
    pub records: u64,
}

pub fn open(path: &Path, workers: usize) -> Result<(Header, Reader<Box<dyn Read + Send>>)> {
    let f = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let w = NonZero::new(workers.max(1)).unwrap();
    let inner = noodles_bgzf::io::MultithreadedReader::with_worker_count(w, f);
    let r: Box<dyn Read + Send> = Box::new(BufReader::with_capacity(4 << 20, inner));
    from_reader(r).with_context(|| format!("reading {}", path.display()))
}

pub fn from_reader<R: Read>(mut r: R) -> Result<(Header, Reader<R>)> {
    let mut magic = [0u8; 4];
    r.read_exact(&mut magic).context("BAM magic")?;
    if &magic != b"BAM\x01" {
        bail!("not a BAM file (magic {magic:?})");
    }
    let l_text = read_i32(&mut r)?;
    if l_text < 0 {
        bail!("negative header text length");
    }
    io::copy(&mut (&mut r).take(l_text as u64), &mut io::sink())?;
    let n_ref = read_i32(&mut r)?;
    if n_ref < 0 {
        bail!("negative reference count");
    }
    let mut refs = Vec::with_capacity(n_ref as usize);
    for _ in 0..n_ref {
        let l_name = read_i32(&mut r)?;
        if l_name <= 0 {
            bail!("bad reference name length {l_name}");
        }
        let mut name = vec![0u8; l_name as usize];
        r.read_exact(&mut name)?;
        if name.last() == Some(&0) {
            name.pop();
        }
        let l_ref = read_i32(&mut r)?;
        if l_ref < 0 {
            bail!("negative reference length");
        }
        refs.push((String::from_utf8(name).context("reference name")?, l_ref as u32));
    }
    Ok((Header { refs }, Reader { r, buf: Vec::with_capacity(1 << 12), records: 0 }))
}

impl<R: Read> Reader<R> {
    /// The next record, or None at the end of the file.
    pub fn next_record(&mut self) -> Result<Option<Record<'_>>> {
        let mut len = [0u8; 4];
        // A clean end of file is only allowed before a record's length field.
        match read_full(&mut self.r, &mut len)? {
            0 => return Ok(None),
            4 => {}
            n => bail!("truncated BAM: {n} bytes of a record length"),
        }
        let block = u32::from_le_bytes(len) as usize;
        if block < 32 {
            bail!("BAM record {} too short ({block} bytes)", self.records + 1);
        }
        self.buf.resize(block, 0);
        self.r.read_exact(&mut self.buf).with_context(|| format!("truncated BAM record {}", self.records + 1))?;
        self.records += 1;
        let b = &self.buf;
        let ref_id = i32::from_le_bytes(b[0..4].try_into().unwrap());
        let pos = i32::from_le_bytes(b[4..8].try_into().unwrap());
        let l_read_name = b[8] as usize;
        let n_cigar = u16::from_le_bytes(b[12..14].try_into().unwrap()) as usize;
        let flag = u16::from_le_bytes(b[14..16].try_into().unwrap());
        let l_seq = u32::from_le_bytes(b[16..20].try_into().unwrap());
        let c0 = 32 + l_read_name;
        let c1 = c0 + 4 * n_cigar;
        if c1 > block {
            bail!("BAM record {} is shorter than its CIGAR", self.records);
        }
        Ok(Some(Record { ref_id, pos, flag, l_seq, index: self.records, cigar: &b[c0..c1] }))
    }
}

fn read_i32(r: &mut impl Read) -> Result<i32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(i32::from_le_bytes(b))
}

fn read_full(r: &mut impl Read, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}
