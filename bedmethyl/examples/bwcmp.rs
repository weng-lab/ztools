//! Compares the data of two bigWigs value by value (not bytes: zoom levels and block
//! layout differ between writers). Exit 0 when every chromosome has identical
//! (start, end, value) records.
//!
//!   bwcmp A.bw B.bw

use std::collections::BTreeMap;

use bigtools::BigWigRead;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.len() != 2 {
        eprintln!("usage: bwcmp A.bw B.bw");
        std::process::exit(2);
    }
    let mut x = BigWigRead::open_file(&a[0]).expect("open A");
    let mut y = BigWigRead::open_file(&a[1]).expect("open B");
    let cx: BTreeMap<String, u32> = x.chroms().iter().map(|c| (c.name.clone(), c.length)).collect();
    let cy: BTreeMap<String, u32> = y.chroms().iter().map(|c| (c.name.clone(), c.length)).collect();
    let mut bad = 0u64;
    let mut total = 0u64;
    for (name, &len) in &cx {
        let ix = x.get_interval(name, 0, len).expect("read A");
        let iy = match cy.get(name) {
            Some(&l) => y.get_interval(name, 0, l).expect("read B"),
            None => {
                let n = ix.count();
                if n > 0 {
                    println!("{name}: {n} values in A, chromosome missing from B");
                    bad += n as u64;
                }
                continue;
            }
        };
        let (mut n, mut diff) = (0u64, 0u64);
        let mut ix = ix.map(|v| v.unwrap());
        let mut iy = iy.map(|v| v.unwrap());
        loop {
            match (ix.next(), iy.next()) {
                (None, None) => break,
                (Some(p), Some(q)) => {
                    n += 1;
                    if p.start != q.start || p.end != q.end || p.value.to_bits() != q.value.to_bits() {
                        if diff < 5 {
                            println!("{name}: A {}-{} {}  B {}-{} {}", p.start, p.end, p.value, q.start, q.end, q.value);
                        }
                        diff += 1;
                    }
                }
                (p, q) => {
                    let rest = p.is_some() as u64 + ix.count() as u64 + q.is_some() as u64 + iy.count() as u64;
                    println!("{name}: lengths differ ({rest} extra records)");
                    diff += rest;
                    break;
                }
            }
        }
        total += n;
        bad += diff;
    }
    for (name, &l) in &cy {
        if !cx.contains_key(name) {
            let n = y.get_interval(name, 0, l).expect("read B").count();
            if n > 0 {
                println!("{name}: {n} values in B, chromosome missing from A");
                bad += n as u64;
            }
        }
    }
    println!("{total} records compared, {bad} differ");
    std::process::exit(if bad == 0 { 0 } else { 1 });
}
