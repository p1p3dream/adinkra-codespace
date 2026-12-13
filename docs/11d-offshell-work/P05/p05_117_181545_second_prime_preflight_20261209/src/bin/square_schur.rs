use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::fs;
const P: i128 = 65521;
const Q: i128 = P * P;
fn m(x: i128) -> i128 {
    x.rem_euclid(Q)
}
fn inv(x: i128) -> i128 {
    let (mut r, mut n, mut s, mut t) = (Q, m(x), 0, 1);
    while n != 0 {
        let q = r / n;
        (r, n, s, t) = (n, r - q * n, t, s - q * t);
    }
    assert_eq!(r, 1);
    m(s)
}
fn schur(mut a: Vec<Vec<i128>>) -> (i128, i128) {
    let n = a.len() - 1;
    assert!(a.iter().all(|r| r.len() == n + 1));
    let mut d = 1;
    for j in 0..n {
        let i = (j..n)
            .find(|&i| a[i][j] % P != 0)
            .expect("pivot not a unit");
        if i != j {
            a.swap(i, j);
            d = m(-d);
        }
        let x = a[j][j];
        d = m(d * x);
        let t = inv(x);
        for i in j + 1..=n {
            let s = m(a[i][j] * t);
            for k in j..=n {
                a[i][k] = m(a[i][k] - s * a[j][k]);
            }
        }
    }
    (d, a[n][n])
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 2);
    // Synthetic: a unit pivot and a residual invisible at p but visible at p^2.
    assert_eq!(
        schur(vec![vec![Q - 1, Q - 2], vec![Q - 3, Q - 6 + P]]),
        (Q - 1, P)
    );
    let b = fs::read(&a[1]).unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&b)),
        "b536d3831362b5a32235dc555f13f0d5797a6ef72f9a344b5c2565735c4aed85"
    );
    let d: Value = serde_json::from_slice(&b).unwrap();
    let rows: Vec<Vec<i128>> = serde_json::from_value(d["matrix"].clone()).unwrap();
    let coords: Vec<[u16; 4]> = serde_json::from_value(d["rows"].clone()).unwrap();
    let mut rr: Vec<usize> = serde_json::from_value(d["minor_rows"].clone()).unwrap();
    let mut cc: Vec<usize> = serde_json::from_value(d["minor_columns"].clone()).unwrap();
    assert_eq!((rr.len(), cc.len()), (89, 89));
    assert!(!rr.contains(&10));
    assert!(!cc.contains(&89));
    rr.push(10);
    cc.push(89);
    // Archived residues establish only the base determinant and residual. High digits of this computation are discarded.
    let (det, res) = schur(
        rr.iter()
            .map(|i| cc.iter().map(|j| rows[*i][*j]).collect())
            .collect(),
    );
    assert_eq!((det % P, res % P), (33093, 0));
    let tsv = rr
        .iter()
        .map(|&i| {
            let [r, t, u, b] = coords[i];
            format!("{r}\t{t}\t{u}\t{b}\n")
        })
        .collect::<String>();
    println!(
        "{}",
        json!({"modulus":Q,"addresses":rr,"columns":cc,"rows_tsv":tsv,"rows_sha":format!("{:x}",Sha256::digest(tsv.as_bytes())),"expected_unit_det_mod_p":33093,"expected_discriminant_mod_p":0,"decision":"one lifted Schur residue: divisible by p and nonzero mod p^2 excludes; zero is inconclusive; stop after this row","synthetic_unit_control":true,"physical_reads":0})
    );
}
