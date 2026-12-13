use serde_json::{Value, json};
use sha2::{Digest, Sha256};
fn m(x: i64) -> i64 {
    x.rem_euclid(65521)
}
fn inv(mut a: i64) -> i64 {
    assert_ne!(a, 0);
    let mut n = 65519;
    let mut o = 1;
    while n > 0 {
        if n & 1 == 1 {
            o = m(o * a);
        }
        a = m(a * a);
        n >>= 1;
    }
    o
}
fn main() {
    let a = std::env::args().nth(1).unwrap();
    let b = std::fs::read(a).unwrap();
    let sha = format!("{:x}", Sha256::digest(&b));
    assert_eq!(
        sha,
        "7fff4a79cced9165e5269aa9a96ebf481da33f3c7355f930b8f5396f0970f6e8"
    );
    let d: Value = serde_json::from_slice(&b).unwrap();
    let u: Vec<Vec<i64>> = serde_json::from_value(d["matrix"].clone()).unwrap();
    assert_eq!(u.len(), 146);
    assert!(u.iter().all(|r| r.len() == 50));
    let mut a = u.clone();
    let mut pc = vec![];
    for c in 0..50 {
        let r = pc.len();
        let Some(i) = (r..a.len()).rev().find(|&i| a[i][c] != 0) else {
            continue;
        };
        a.swap(i, r);
        let z = inv(a[r][c]);
        for x in &mut a[r] {
            *x = m(*x * z);
        }
        for i in 0..a.len() {
            if i != r {
                let z = a[i][c];
                for k in 0..50 {
                    a[i][k] = m(a[i][k] - z * a[r][k]);
                }
            }
        }
        pc.push(c);
    }
    assert_eq!(pc.len(), 49);
    let f = (0..50).find(|j| !pc.contains(j)).unwrap();
    let mut k = vec![0; 50];
    k[f] = 1;
    for (i, &j) in pc.iter().enumerate() {
        k[j] = m(-a[i][f]);
    }
    assert!(
        u.iter()
            .all(|r| m(r.iter().zip(&k).map(|(x, y)| x * y).sum()) == 0)
    );
    println!(
        "{}",
        json!({"schema":"p05-91960-constant-lowest-pole-kernel-v1","prime":65521,"join_sha":sha,"rank":49,"columns":d["columns"],"free_column":f,"generator":k,"verified_rows":146,"physical_reads":0})
    );
}
