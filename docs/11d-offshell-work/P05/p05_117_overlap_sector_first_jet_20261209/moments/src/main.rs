use num_bigint::BigInt;
use num_rational::BigRational as Q;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap as Map, env, fs};
fn q(s: i64) -> Q {
    Q::from_integer(s.into())
}
fn s(n: u32) -> i64 {
    1 - 2 * (n % 2) as i64
}
fn h(p: u8) -> i64 {
    s((p & 5).count_ones())
}
fn step(p: u8, u: u8, mutate: bool) -> Option<(u8, i64)> {
    if p == 16 {
        return Some((u, s(u.count_ones())));
    }
    let i = p.min(15 - p);
    let b = 1u8 << i;
    if (u & b != 0) != (p >= 8) {
        return None;
    }
    let c = s((u & (b - 1)).count_ones())
        * if p >= 8 {
            2 * h(p) * if mutate { -1 } else { 1 }
        } else {
            1
        };
    Some((u ^ b, c))
}
type Proj = Map<(u8, u8), Q>;
fn trace(a: &Proj, word: &[u8], mutate: bool) -> Q {
    let mut sum = q(0);
    for i in 0..=255u8 {
        let mut state = Some((i, 1i64));
        for &p in word.iter().rev() {
            state = state.and_then(|(u, z)| step(p, u, mutate).map(|(v, k)| (v, z * k)));
        }
        if let Some((j, z)) = state {
            if let Some(v) = a.get(&(i, j)) {
                sum += q(z) * v;
            }
        }
    }
    sum
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3);
    let raw = fs::read(&a[1]).unwrap();
    let sha = format!("{:x}", Sha256::digest(&raw));
    assert_eq!(sha, a[2]);
    let js: Value = serde_json::from_slice(&raw).unwrap();
    let mut results = Vec::new();
    for t in js["sectors"].as_array().unwrap() {
        let d = t["dimension"].as_i64().unwrap();
        let parity = if d == 128 { -1 } else { 1 };
        assert!([44, 84, 128].contains(&d));
        let mut a = Map::new();
        for z in t["entries"].as_array().unwrap() {
            let i = z[0].as_u64().unwrap() as u8;
            let j = z[1].as_u64().unwrap() as u8;
            assert_eq!(s(i.count_ones()), parity);
            assert_eq!(s(j.count_ones()), parity);
            let parse = |n: usize| z[n].as_str().unwrap().parse::<BigInt>().unwrap();
            assert!(a.insert((i, j), Q::new(parse(2), parse(3))).is_none());
        }
        assert_eq!(trace(&a, &[], false), q(d));
        assert_eq!(trace(&a, &[16, 16], false), q(d));
        assert_eq!(trace(&a, &[16], false), q(d * parity));
        let mut pair = 0;
        let mut odd = 0;
        let mut mixed = 0;
        let mut mutations = 0;
        for p in 0..16u8 {
            for w in [vec![p], vec![p, 16], vec![16, p]] {
                assert_eq!(trace(&a, &w, false), q(0));
                odd += 1;
            }
            for j in 0..16u8 {
                let x = if p + j == 15 { h(p) * d } else { 0 };
                assert_eq!(trace(&a, &[p, j], false), q(x));
                pair += 1;
                assert_eq!(trace(&a, &[p, 16, j, 16], false), q(-x));
                mixed += 1;
                assert_eq!(trace(&a, &[p, j, 16], false), q(x * parity));
                mutations += usize::from(trace(&a, &[p, j], true) != q(x));
            }
        }
        assert_eq!(mutations, 16);
        results.push(json!({"dimension":d,"parity":parity,"trace":d,"pair_checks":pair,"odd_checks":odd,"double_mixed_checks":mixed,"wrong_annihilator_sign_failures":mutations}));
    }
    assert_eq!(results.len(), 3);
    println!(
        "{}",
        json!({"schema":"p05-sector-normalized-clifford-moments-v1","projector_sha":sha,"sectors":results})
    );
}
