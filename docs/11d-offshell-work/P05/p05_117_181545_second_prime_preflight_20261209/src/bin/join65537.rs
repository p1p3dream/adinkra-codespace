use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
};
const P: i64 = 65537;
fn m(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn inv(mut a: i64) -> i64 {
    assert_ne!(m(a), 0);
    let mut b = P - 2;
    let mut x = 1;
    while b > 0 {
        if b & 1 != 0 {
            x = m(x * a)
        }
        a = m(a * a);
        b >>= 1;
    }
    x
}
fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    assert_eq!(args.len(), 4);
    let mut rows = vec![];
    let mut matrix: Vec<Vec<i64>> = vec![];
    let mut columns = vec![];
    let mut parents = vec![];
    for (ix, path) in args.iter().enumerate() {
        let b = fs::read(path).unwrap();
        let d: Value = serde_json::from_slice(&b).unwrap();
        let r: Vec<[u16; 4]> = serde_json::from_value(d["rows"].clone()).unwrap();
        let c: Vec<String> = serde_json::from_value(d["columns"].clone()).unwrap();
        let a: Vec<Vec<i64>> = serde_json::from_value(d["matrix"].clone()).unwrap();
        assert_eq!(d["prime"], P);
        assert_eq!(
            d["sites_sha"],
            "046eb9af79bbc36252e8ee7d2c4f5620a27672313e740c4c9fe20c71592f57ce"
        );
        assert_eq!(r.len(), 97);
        assert_eq!(c.len(), [4, 16, 30, 40][ix]);
        assert_eq!(r.len(), a.len());
        if ix == 0 {
            rows = r.clone();
            matrix = vec![vec![]; r.len()];
        }
        assert_eq!(r, rows);
        assert_eq!(r.len(), r.iter().collect::<BTreeSet<_>>().len());
        for (x, y) in matrix.iter_mut().zip(a) {
            assert_eq!(c.len(), y.len());
            assert!(y.iter().all(|v| (0..P).contains(v)));
            x.extend(y);
        }
        columns.extend(c);
        parents.push(format!("{:x}", Sha256::digest(b)));
    }
    assert_eq!(columns.iter().collect::<BTreeSet<_>>().len(), 90);
    let mut basis = BTreeMap::<usize, Vec<i64>>::new();
    let mut pivots = vec![];
    for (i, v) in matrix.iter().enumerate() {
        let mut w = v.clone();
        for (&k, b) in &basis {
            let s = w[k];
            for j in k..90 {
                w[j] = m(w[j] - s * b[j]);
            }
        }
        if let Some(k) = w.iter().position(|&x| x != 0) {
            let iv = inv(w[k]);
            for x in &mut w {
                *x = m(*x * iv);
            }
            assert!(basis.insert(k, w).is_none());
            pivots.push(i);
        }
    }
    let rank = pivots.len();
    let mut det = 1;
    let pcs: Vec<_> = basis.keys().copied().collect();
    let mut a: Vec<Vec<i64>> = pivots
        .iter()
        .map(|&i| pcs.iter().map(|&j| matrix[i][j]).collect())
        .collect();
    for j in 0..rank {
        let i = (j..rank).find(|&i| a[i][j] != 0).unwrap();
        if i != j {
            a.swap(i, j);
            det = -det;
        }
        let v = a[j][j];
        det = m(det * v);
        let iv = inv(v);
        for i in j + 1..rank {
            let x = m(iv * a[i][j]);
            for k in j..rank {
                a[i][k] = m(a[i][k] - x * a[j][k]);
            }
        }
    }
    println!(
        "{}",
        json!({"prime":P,"columns":columns,"rows":rows,"matrix":matrix,"rank":rank,"minor_rows":pivots,"minor_columns":pcs,"det_mod":det,"parent_hashes":parents})
    );
}
