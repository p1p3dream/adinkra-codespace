use serde_json::json;
use sha2::{Digest, Sha256};
use std::{env, fs};
const P: i64 = 65521;
const C: i64 = 41224;
fn md(z: i64) -> i64 {
    z.rem_euclid(P)
}
fn s(z: usize) -> i64 {
    if z.count_ones() % 2 == 0 { 1 } else { -1 }
}
fn fold(m: usize) -> usize {
    (m & 255) ^ usize::from(((m >> 8) as u8).reverse_bits())
}
fn h(x: &[u8]) -> String {
    format!("{:x}", Sha256::digest(x))
}
fn weights(t: usize, u: usize) -> [i64; 2] {
    let mut z = vec![0i64; 65536];
    z[0] = 61153;
    assert_eq!(md(65536 * z[0]), 1);
    for m in 1usize..65536 {
        let j = m.trailing_zeros() as usize;
        let k = 15 - j;
        let b = k.min(j);
        let n = m ^ (1 << j);
        let w = t ^ fold(m);
        let p = s(w) * s(u);
        let g = s(b & 5);
        let other = if n >> k & 1 != 0 {
            p * g * s(n & ((1 << k) - 1)) * z[n ^ (1 << k)]
        } else {
            0
        };
        let gm = if (w >> b & 1 != 0) == (j < 8) {
            s(w & ((1 << b) - 1)) * if j < 8 { 2 * g } else { 1 }
        } else {
            0
        };
        z[m] = md(-(other + C * gm * z[n]) * p * s(n & ((1 << j) - 1)));
    }
    [z[0], z[65535]]
}
fn main() {
    let a: Vec<_> = env::args().collect();
    let v = fs::read(&a[1]).unwrap();
    assert_eq!(
        h(&v),
        "77f5afd67160481fa84909b01ed2ffc848d28b52ee2a09897224afc44c957ee5"
    );
    let rows: Vec<_> = std::str::from_utf8(&v)
        .unwrap()
        .lines()
        .map(|l| {
            let [r, t, u]: [usize; 3] = l
                .split_ascii_whitespace()
                .map(|x| x.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            let [z, e] = weights(t, u);
            assert_eq!(e, md(s(t) * z));
            json!([[r, t, u], z, e, s(t)])
        })
        .collect();
    assert_eq!(rows.len(), 8);
    println!(
        "{}",
        json!({"schema":"p05-residual-full-mask-unit-control-v1","positions_sha":h(&v),"empty_top_ratio":rows,"source":"right annihilation triangular recurrence from archived frameaudit, no seed loads"})
    );
}
