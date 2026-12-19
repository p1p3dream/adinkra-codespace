use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, fs};
fn sha(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn inv(a: i64, p: i64) -> i64 {
    let (mut r, mut z, mut s, mut t) = (p, a, 0, 1);
    while z != 0 {
        let q = r / z;
        (r, z, s, t) = (z, r - q * z, t, s - q * t);
    }
    assert_eq!(r, 1);
    s.rem_euclid(p)
}
fn rr(x: i64, m: i64, b: i64) -> Option<[i64; 2]> {
    let (mut r, mut z, mut t, mut s) = (m, x, 0, 1);
    while z.abs() > b {
        let q = r / z;
        (r, z, t, s) = (z, r - q * z, s, t - q * s);
    }
    if s == 0 || s.abs() > b {
        return None;
    }
    if s < 0 {
        s = -s;
        z = -z;
    }
    assert_eq!((x * s - z).rem_euclid(m), 0);
    let (mut a, mut b) = (m, s);
    while b != 0 {
        (a, b) = (b, a % b);
    }
    if a != 1 {
        return None;
    }
    Some([z, s])
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 3);
    let b = fs::read(&args[1]).unwrap();
    let c = fs::read(&args[2]).unwrap();
    assert_eq!(
        sha(&b),
        "3eb5ce7d58de0bf2b8dfd734a6b7726158d3b7d3e933ede14057a07e875d4aa0"
    );
    let old: Value = serde_json::from_slice(&b).unwrap();
    let new: Value = serde_json::from_slice(&c).unwrap();
    let (p, q) = (65521i64, 65537i64);
    assert_eq!(new["prime"], q);
    assert_eq!(old["prime"], p);
    let mat: Vec<Vec<i64>> = serde_json::from_value(new["matrix"].clone()).unwrap();
    assert_eq!(old["columns"], new["columns"]);
    assert_eq!(mat.len(), 97);
    let mut g = BTreeMap::<usize, Vec<i64>>::new();
    for v in &mat {
        let mut r = v.clone();
        assert_eq!(r.len(), 90);
        for (&k, c) in &g {
            let a = r[k];
            for j in k..90 {
                r[j] = (r[j] - a * c[j]).rem_euclid(q);
            }
        }
        if let Some(j) = r.iter().position(|x| *x != 0) {
            let h = inv(r[j], q);
            for x in &mut r {
                *x = (*x * h).rem_euclid(q);
            }
            assert!(g.insert(j, r).is_none());
        }
    }
    assert_eq!(g.len(), 89);
    assert_eq!(new["rank"], 89);
    let f = (0..90).find(|i| !g.contains_key(i)).unwrap();
    let mut z = vec![0; 90];
    z[f] = 1;
    for (&j, r) in g.iter().rev() {
        z[j] = (-r
            .iter()
            .zip(&z)
            .skip(j + 1)
            .map(|(a, b)| a * b)
            .sum::<i64>())
        .rem_euclid(q);
    }
    assert!(mat.iter().all(|r| {
        r.iter()
            .zip(&z)
            .map(|(a, b)| a * b)
            .sum::<i64>()
            .rem_euclid(q)
            == 0
    }));
    let k0: Vec<[i64; 2]> = serde_json::from_value(old["kernel"][0]["entries"].clone()).unwrap();
    let mut u = vec![0; 90];
    for [i, x] in k0 {
        u[i as usize] = x;
    }
    let scale = inv(u[f], p);
    for x in &mut u {
        *x = (*x * scale).rem_euclid(p);
    }
    let crt: Vec<_> = u
        .iter()
        .zip(&z)
        .map(|(a, b)| a + p * ((b - a) * inv(p, q)).rem_euclid(q))
        .collect();
    let pairs: Vec<_> = crt.iter().map(|&x| rr(x, p * q, 4096)).collect();
    let recovered = pairs.iter().filter(|x| x.is_some()).count();
    println!(
        "{}",
        json!({"common_free_column":f,"base_join_sha":sha(&b),"second_join_sha":sha(&c),"base_line":u,"second_line":z,"crt_height_4096_candidates":pairs,"small_rational_coordinates":recovered,"scope":"two reductions and optional bounded rational candidates; not an exact Q(c) physical kernel","physical_reads":0})
    );
}
