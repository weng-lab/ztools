//! Streaming per-strand depth, the same numbers `bedtools genomecov -ibam -bg -strand ±` prints.
//!
//! bedtools fills an array of per-base start/end counters for the whole chromosome and walks
//! it once the chromosome is done. Here a coordinate-sorted BAM is swept instead: when a read
//! starts at position s, no later read can change the depth before s, so everything before s
//! is final and can be written out. Pending block ends sit in a min-heap whose size is about
//! the read depth, so memory stays at a few MB whatever the chromosome length.
//!
//! Which bases a read covers (bedtools `GetBamBlocks(bam, …, breakOnDeletionOps=true,
//! breakOnSkipOps=false)`, as genomecov calls it without `-split`):
//!   M = X  cover and advance
//!   D      advance without covering (ends a block)
//!   N      cover and advance (no -split)
//!   I S H P  nothing
//! Blocks are clipped to the chromosome length.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

/// Reference blocks [start, end) covered by one alignment starting at `pos`.
pub fn blocks(pos: u32, cigar: impl Iterator<Item = (u8, u32)>, out: &mut Vec<(u32, u32)>) {
    out.clear();
    let mut cur = pos as u64;
    let mut start = cur;
    for (op, len) in cigar {
        let len = len as u64;
        match op {
            0 | 7 | 8 | 3 => cur += len,           // M = X N
            2 => {                                  // D: close the block, skip the gap
                if cur > start {
                    out.push((start as u32, cur as u32));
                }
                cur += len;
                start = cur;
            }
            _ => {}                                 // I S H P (and unknown codes)
        }
    }
    if cur > start {
        out.push((start as u32, cur.min(u32::MAX as u64) as u32));
    }
}

/// One strand of one chromosome.
pub struct Sweep {
    len: u32,
    cur: u32,
    depth: u32,
    /// (pos << 1) | is_start; a min-heap via Reverse.
    heap: BinaryHeap<Reverse<u64>>,
    /// The interval being extended: (start, end, depth).
    pend: Option<(u32, u32, u32)>,
}

impl Sweep {
    pub fn new() -> Self {
        Sweep { len: 0, cur: 0, depth: 0, heap: BinaryHeap::new(), pend: None }
    }

    pub fn start_chrom(&mut self, len: u32) {
        debug_assert!(self.heap.is_empty() && self.depth == 0 && self.pend.is_none());
        self.len = len;
        self.cur = 0;
    }

    /// Adds one alignment's blocks. `pos` is the record's position (what the BAM is sorted
    /// by), which must not be below the previous record's (checked by the caller). Blocks can
    /// start after `pos` (a CIGAR that starts with D), so only `pos` is safe to advance to.
    pub fn add(&mut self, pos: u32, blocks: &[(u32, u32)], emit: &mut impl FnMut(u32, u32, u32)) {
        if blocks.is_empty() || pos >= self.len {
            return;
        }
        self.advance(pos, emit);
        for &(bs, be) in blocks {
            let be = be.min(self.len);
            if bs >= be {
                continue;
            }
            if bs == self.cur {
                // Starts at the current position: count it now.
                self.depth += 1;
            } else {
                self.heap.push(Reverse(((bs as u64) << 1) | 1));
            }
            self.heap.push(Reverse((be as u64) << 1));
        }
    }

    /// Everything before `s` is final: write it out and move to `s`.
    fn advance(&mut self, s: u32, emit: &mut impl FnMut(u32, u32, u32)) {
        while let Some(&Reverse(e)) = self.heap.peek() {
            let p = (e >> 1) as u32;
            if p > s {
                break;
            }
            self.heap.pop();
            if p > self.cur {
                self.out(self.cur, p, emit);
                self.cur = p;
            }
            if e & 1 == 1 {
                self.depth += 1;
            } else {
                self.depth -= 1;
            }
        }
        if s > self.cur {
            self.out(self.cur, s, emit);
            self.cur = s;
        }
    }

    /// The chromosome is done: drain every pending end and write the last interval.
    pub fn finish(&mut self, emit: &mut impl FnMut(u32, u32, u32)) {
        self.advance(self.len, emit);
        debug_assert_eq!(self.depth, 0);
        self.depth = 0;
        self.heap.clear();
        if let Some((a, b, d)) = self.pend.take() {
            emit(a, b, d);
        }
    }

    fn out(&mut self, a: u32, b: u32, emit: &mut impl FnMut(u32, u32, u32)) {
        if self.depth == 0 {
            return;
        }
        match &mut self.pend {
            Some((_, pe, pd)) if *pe == a && *pd == self.depth => *pe = b,
            _ => {
                if let Some((x, y, d)) = self.pend.replace((a, b, self.depth)) {
                    emit(x, y, d);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cig(s: &str) -> Vec<(u8, u32)> {
        let mut v = Vec::new();
        let mut n = 0u32;
        for c in s.chars() {
            if let Some(d) = c.to_digit(10) {
                n = n * 10 + d;
            } else {
                v.push(("MIDNSHP=X".find(c).unwrap() as u8, n));
                n = 0;
            }
        }
        v
    }

    #[test]
    fn blocks_follow_bedtools_rules() {
        let mut b = Vec::new();
        blocks(100, cig("5S10M2I5M3D4M100N6=1X4H").into_iter(), &mut b);
        // 10M2I5M = 15 covered, 3D gap, 4M100N6=1X = 111 covered (N counts without -split)
        assert_eq!(b, vec![(100, 115), (118, 229)]);
        blocks(0, cig("3D5M").into_iter(), &mut b);
        assert_eq!(b, vec![(3, 8)]);
        blocks(0, cig("5S").into_iter(), &mut b);
        assert!(b.is_empty());
    }

    fn naive(len: u32, reads: &[Vec<(u32, u32)>]) -> Vec<(u32, u32, u32)> {
        let mut d = vec![0u32; len as usize];
        for r in reads {
            for &(s, e) in r {
                for p in s..e.min(len) {
                    d[p as usize] += 1;
                }
            }
        }
        let mut out: Vec<(u32, u32, u32)> = Vec::new();
        for (p, &v) in d.iter().enumerate() {
            let p = p as u32;
            if v == 0 {
                continue;
            }
            match out.last_mut() {
                Some((_, e, dv)) if *e == p && *dv == v => *e = p + 1,
                _ => out.push((p, p + 1, v)),
            }
        }
        out
    }

    #[test]
    fn sweep_matches_a_per_base_array() {
        // xorshift, no dependency
        let mut x = 0x9e3779b97f4a7c15u64;
        let mut rnd = |m: u32| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x % m as u64) as u32
        };
        for round in 0..200 {
            let len = 50 + rnd(3000);
            let mut reads: Vec<(u32, Vec<(u32, u32)>)> = Vec::new();
            let mut pos = 0u32;
            for _ in 0..rnd(400) {
                pos += rnd(if round % 3 == 0 { 2 } else { 20 });
                let mut c = Vec::new();
                if rnd(4) == 0 {
                    c.push((4u8, 1 + rnd(5)));
                }
                if rnd(10) == 0 {
                    c.push((2u8, 1 + rnd(30))); // leading D: first block starts after pos
                }
                for _ in 0..1 + rnd(4) {
                    c.push(([0u8, 0, 0, 1, 2, 3, 7, 8][rnd(8) as usize], 1 + rnd(60)));
                }
                let mut b = Vec::new();
                blocks(pos, c.into_iter(), &mut b);
                if !b.is_empty() {
                    reads.push((pos, b));
                }
            }
            let mut sw = Sweep::new();
            sw.start_chrom(len);
            let mut got = Vec::new();
            let mut emit = |a, b, d| got.push((a, b, d));
            for (p, r) in &reads {
                sw.add(*p, r, &mut emit);
            }
            sw.finish(&mut emit);
            let blocks: Vec<Vec<(u32, u32)>> = reads.into_iter().map(|(_, b)| b).collect();
            assert_eq!(got, naive(len, &blocks), "round {round}");
        }
    }
}
