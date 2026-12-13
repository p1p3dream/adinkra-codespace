use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;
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
fn load(p: &str) -> (Value, String) {
    let b = std::fs::read(p).unwrap();
    (
        serde_json::from_slice(&b).unwrap(),
        format!("{:x}", Sha256::digest(&b)),
    )
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 7);
    let (base, bs) = load(&a[1]);
    let (k, ks) = load(&a[2]);
    assert_eq!(
        bs,
        "c5effd4e805f033461e46ae3f40bd38992f3668fc0e7df8118abc2c77ef93af9"
    );
    assert_eq!(
        ks,
        "a4469534add8f4785adca6b13b75cdbc132bca6b4f6c2c796f9b019fcbad8bac"
    );
    assert_eq!(k["join_sha"], base["lowest_join_sha"]);
    assert_eq!(k["columns"], base["columns"]);
    let v: Vec<i64> = serde_json::from_value(k["generator"].clone()).unwrap();
    let mut old: Vec<[u16; 4]> = serde_json::from_value(base["rows"].clone()).unwrap();
    let mut matrix: Vec<Vec<i64>> = serde_json::from_value(base["matrix"].clone()).unwrap();
    let mut a2 = vec![Vec::<i64>::new(); 8];
    let mut cols = vec![];
    let mut fresh = vec![];
    let mut pins = vec![];
    for (j, f) in [1, 3, 5, 7].into_iter().zip(&a[3..]) {
        let (p, hs) = load(f);
        pins.push(hs);
        assert_eq!(p["prime"], 65521);
        assert_eq!(p["boost"], -3);
        assert_eq!(
            p["sites_sha"],
            "1547cec29aba0d301051e6cef5654f1f48f3b0bfbb8b2c47590800e84d5dea2c"
        );
        let rows: Vec<[u16; 4]> = serde_json::from_value(p["rows"].clone()).unwrap();
        assert_eq!(rows.len(), 8);
        if j == 1 {
            fresh = rows;
        } else {
            assert_eq!(fresh, rows);
        }
        let c: Vec<String> = serde_json::from_value(p["columns"].clone()).unwrap();
        let r: Vec<Vec<i64>> = serde_json::from_value(p["matrix"].clone()).unwrap();
        assert_eq!(r.len(), 8);
        for (a, b) in a2.iter_mut().zip(r) {
            assert_eq!(b.len(), c.len());
            assert!(b.iter().all(|v| (0..65521).contains(v)));
            a.extend(b);
        }
        cols.extend(c);
    }
    assert_eq!(json!(cols), base["columns"]);
    assert_eq!(old.len(), 162);
    assert!(fresh.iter().all(|r| !old.contains(r)));
    assert_eq!(fresh.iter().collect::<BTreeSet<_>>().len(), 8);
    let value = |r: &Vec<i64>| m(r.iter().zip(&v).map(|(x, y)| x * y).sum());
    assert!(matrix.iter().all(|r| value(r) == 0));
    let residuals = a2.iter().map(value).collect::<Vec<_>>();
    let mut take: Vec<usize> = serde_json::from_value(base["minor_rows"].clone()).unwrap();
    assert_eq!(take.len(), 49);
    old.extend(fresh);
    matrix.extend(a2);
    let mut det = 0;
    if let Some(ix) = residuals.iter().position(|&x| x != 0) {
        take.push(162 + ix);
        let mut b = take.iter().map(|&j| matrix[j].clone()).collect::<Vec<_>>();
        det = 1;
        for j in 0..50 {
            let i = (j..50).find(|&i| b[i][j] != 0).unwrap();
            if i != j {
                b.swap(i, j);
                det = m(-det);
            }
            let p = b[j][j];
            det = m(det * p);
            let q = inv(p);
            for i in j + 1..50 {
                let z = m(b[i][j] * q);
                for k in j..50 {
                    b[i][k] = m(b[i][k] - z * b[j][k]);
                }
            }
        }
        assert_eq!(det, m(3145 * residuals[ix]));
    }
    let kind = if det == 0 { 49 } else { 50 };
    let row_keys = old
        .iter()
        .enumerate()
        .map(|(i, r)| json!([if i < 146 { -5 } else if i<162 {-4} else {-3}, r]))
        .collect::<Vec<_>>();
    println!(
        "{}",
        json!({"schema":"p05-91960-three-boost-append-v1","prime":65521,"columns":cols,"rows":old,"row_keys":row_keys,"matrix":matrix,"rank":kind,"full_width_det_mod":det,"minor_rows":take,"kernel_contractions":residuals,"two_boost_join_sha":bs,"lowest_kernel_sha":ks,"boost3_parent_shas":pins})
    );
}
