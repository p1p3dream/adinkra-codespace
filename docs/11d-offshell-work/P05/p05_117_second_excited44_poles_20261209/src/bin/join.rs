use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
};
const P: i64 = 65521;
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
    assert!(args.len() > 0 && args.len() % 4 == 0);
    let mut rows = vec![];
    let mut matrix: Vec<Vec<i64>> = vec![];
    let mut columns = vec![];
    let mut parents = vec![];
    for (ix, path) in args[..4].iter().enumerate() {
        let b = fs::read(path).unwrap();
        let d: Value = serde_json::from_slice(&b).unwrap();
        let r: Vec<[u16; 4]> = serde_json::from_value(d["rows"].clone()).unwrap();
        let c: Vec<String> = serde_json::from_value(d["columns"].clone()).unwrap();
        let a: Vec<Vec<i64>> = serde_json::from_value(d["matrix"].clone()).unwrap();
        assert_eq!(d["prime"], P);
        assert_eq!(c.len(), [2, 8, 16, 22][ix]);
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
    assert_eq!(columns.iter().collect::<BTreeSet<_>>().len(), 48);
    let mut seen: BTreeSet<_> = rows.iter().copied().collect();
    let csizes = [2usize, 8, 16, 22];
    let starts = [0usize, 2, 10, 26, 48];
    let first: Vec<_> = args[..4]
        .iter()
        .map(|p| serde_json::from_slice::<Value>(&fs::read(p).unwrap()).unwrap())
        .collect();
    for panel in args[4..].chunks_exact(4) {
        let mut group = vec![];
        let mut slab = Vec::<Vec<i64>>::new();
        for (g, path) in panel.iter().enumerate() {
            let raw = fs::read(path).unwrap();
            let d: Value = serde_json::from_slice(&raw).unwrap();
            assert_eq!(d["prime"], P);
            assert_eq!(d["transport_sha"], first[g]["transport_sha"]);
            assert_eq!(d["columns"], json!(&columns[starts[g]..starts[g + 1]]));
            let row: Vec<[u16; 4]> = serde_json::from_value(d["rows"].clone()).unwrap();
            let mat: Vec<Vec<i64>> = serde_json::from_value(d["matrix"].clone()).unwrap();
            assert_eq!(row.len(), mat.len());
            if g == 0 {
                group = row.clone();
                slab = vec![vec![]; row.len()];
            }
            assert_eq!(group, row);
            for (line, w) in slab.iter_mut().zip(mat) {
                assert_eq!(w.len(), csizes[g]);
                assert!(w.iter().all(|v| (0..P).contains(v)));
                line.extend(w);
            }
            parents.push(format!("{:x}", Sha256::digest(raw)));
        }
        for r in group {
            assert!(seen.insert(r), "duplicate or replayed row");
            rows.push(r);
        }
        matrix.extend(slab);
    }
    let mut basis = BTreeMap::<usize, Vec<i64>>::new();
    let mut pivots = vec![];
    for (i, v) in matrix.iter().enumerate() {
        let mut w = v.clone();
        for (&k, b) in &basis {
            let s = w[k];
            for j in k..48 {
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
