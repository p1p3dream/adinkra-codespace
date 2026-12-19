use num_bigint::BigInt;
use num_rational::BigRational as Q;
use serde_json::{json, Value as V};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap as M, env, fs, process::Command};
fn sep(a: u16) -> u32 {
    let mut k = 0;
    for i in 0..8 {
        if a >> (15 - i) & 1 == 1 {
            for j in i + 1..8 {
                k += ((a >> j) & 1) as u32 + ((a >> (15 - j)) & 1) as u32;
            }
        }
    }
    k
}
fn rev(a: u16) -> (u16, i32) {
    let b = !a.reverse_bits();
    let mut p = sep(a) + sep(b);
    for i in 0usize..8 {
        let lo = a >> i & 1;
        let hi = a >> (15 - i) & 1;
        let h = (i & 5).count_ones();
        p += match (lo, hi) {
            (0, 0) | (1, 1) => 1 + h,
            (1, 0) => 1,
            (0, 1) => 0,
            _ => unreachable!(),
        };
    }
    (b, if p % 2 == 0 { 1 } else { -1 })
}
fn main() {
    let p = env::args().nth(1).unwrap();
    let raw = fs::read(&p).unwrap();
    let hash = format!("{:x}", Sha256::digest(&raw));
    assert_eq!(
        hash,
        "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796"
    );
    let stream = Command::new("gzip").args(["-dc", &p]).output().unwrap();
    assert!(stream.status.success());
    let v: V = serde_json::from_slice(&stream.stdout).unwrap();
    let mut b = M::new();
    let mut ranges = M::new();
    for x in v["entries"].as_array().unwrap() {
        let r = x[1].as_u64().unwrap() as u8;
        let u = x[2].as_u64().unwrap() as u8;
        let mut m = 0u16;
        let mut last = None;
        for k in x[3].as_array().unwrap() {
            let k = k.as_u64().unwrap() as u8;
            assert!(k < 16 && last.is_none_or(|i| i < k));
            m |= 1 << k;
            last = Some(k);
        }
        let d = r as u32 + 16 - m.count_ones();
        assert_eq!(d as i64, 5 + 2 * x[0].as_i64().unwrap());
        assert!(d % 2 == 1 && m.count_ones() >= 5 - r as u32 && m.count_ones() <= 11 + r as u32);
        assert_eq!((m.count_ones() + u.count_ones()) % 2, 0);
        let ct = ranges.entry((r, m.count_ones())).or_insert(0usize);
        *ct += 1;
        let q = Q::new(
            x[4].to_string().parse::<BigInt>().unwrap(),
            x[5].to_string().parse().unwrap(),
        );
        assert_ne!(q.numer(), &0.into());
        assert!(b.insert((r, u, m), q).is_none());
    }
    let mut eq = 0;
    let mut minus = 0;
    let mut absent = 0;
    let mut neither = 0;
    let mut ex = None;
    for (&(r, u, m), q) in &b {
        let (n, s) = rev(m);
        let (back, t) = rev(n);
        assert_eq!((back, t * s), (m, 1));
        match b.get(&(r, u, n)) {
            None => absent += 1,
            Some(q2) => {
                let a = if s < 0 { -q } else { q.clone() };
                if &a == q2 {
                    eq += 1
                } else if -a == *q2 {
                    minus += 1
                } else {
                    neither += 1;
                    if ex.is_none() {
                        ex = Some((r, u, m, n));
                    }
                }
            }
        }
    }
    assert_eq!(b.len(), 216712);
    assert_eq!(minus, b.len());
    let detector = fs::read(env::args().nth(2).unwrap()).unwrap();
    let detector_sha = format!("{:x}", Sha256::digest(&detector));
    assert_eq!(
        detector_sha,
        "526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b"
    );
    let z: V = serde_json::from_slice(&detector).unwrap();
    let mut read = Q::from_integer(0.into());
    let mut used = 0;
    for c in z["literal_read"].as_array().unwrap() {
        let k = (
            c[0].as_u64().unwrap() as u8,
            c[1].as_u64().unwrap() as u8,
            c[2].as_u64().unwrap() as u16,
        );
        assert_eq!(u32::from(k.0) + 16 - k.2.count_ones(), 5);
        let a = Q::new(
            c[3].as_str().unwrap().parse().unwrap(),
            c[4].as_str().unwrap().parse().unwrap(),
        );
        if let Some(q) = b.get(&k) {
            read += a * q;
            used += 1;
        }
    }
    assert_ne!(read, Q::from_integer(0.into()));
    println!(
        "{}",
        json!({"seed_sha":hash,"ordinary_seed_read":read.to_string(),"canonical_ordinary_read":(read.clone()*BigInt::from(-2)).to_string(),"detector_sha":detector_sha,"nonzero_detector_input_terms":used,"entries":b.len(),"reflection_same":eq,"reflection_opposite":minus,"reflection_absent":absent,"reflection_neither":neither,"first_neither":ex,"degree_bounds_checked":true,"scope":"exact signed complement-reversal on the literal normalized gravitational seed at the archived point, not an additional pole panel","bidegree_counts":ranges.iter().map(|(&(r,w),&n)|[r as usize,w as usize,n]).collect::<Vec<_>>()})
    );
}
