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
    assert!((1..=5).contains(&args.len()));
    let mut rows = vec![];
    let mut matrix: Vec<Vec<i64>> = vec![];
    let mut columns = vec![];
    let mut parents = vec![];
    let mut reserve_parents = vec![];
    let reserve_root = std::env::var_os("P05_RESERVE_ROOT").map(std::path::PathBuf::from);
    for (ix, path) in args.iter().enumerate() {
        let b = fs::read(path).unwrap();
        let d: Value = serde_json::from_slice(&b).unwrap();
        let mut r: Vec<[u16; 4]> = serde_json::from_value(d["rows"].clone()).unwrap();
        let c: Vec<String> = serde_json::from_value(d["columns"].clone()).unwrap();
        let mut a: Vec<Vec<i64>> = serde_json::from_value(d["matrix"].clone()).unwrap();
        assert_eq!(d["prime"], P);
        assert_eq!(d["grade"], [0, 2, 4, 6, 8][ix]);
        assert_eq!(
            d["sites_sha"],
            "0d216bddd23750235da2aeb064a287765a5cc3af1edcc9d319f007c07b745d14"
        );
        assert_eq!(c.len(), [2, 14, 34, 50, 28][ix]);
        assert_eq!(r.len(), a.len());
        assert_eq!(r.len(), 192);
        if let Some(root) = &reserve_root {
            let bytes =
                fs::read(root.join(format!("j{}/matrix.json", [0, 2, 4, 6, 8][ix]))).unwrap();
            let sub: Value = serde_json::from_slice(&bytes).unwrap();
            for k in [
                "prime",
                "grade",
                "columns",
                "transport_sha",
                "seed",
                "tables",
            ] {
                assert_eq!(sub[k], d[k]);
            }
            assert_eq!(
                sub["sites_sha"],
                "b29a618d2519aeef7bf713a5c6d4f4db0bc3b7669bfec9494436601acffd879d"
            );
            let extra: Vec<[u16; 4]> = serde_json::from_value(sub["rows"].clone()).unwrap();
            let values: Vec<Vec<i64>> = serde_json::from_value(sub["matrix"].clone()).unwrap();
            assert_eq!((extra.len(), values.len()), (64, 64));
            assert!(extra.iter().all(|z| z[3] != 65535 && !r.contains(z)));
            r.extend(extra);
            a.extend(values);
            reserve_parents.push(format!("{:x}", Sha256::digest(bytes)));
        }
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
    let width: usize = [2, 14, 34, 50, 28][..args.len()].iter().sum();
    assert_eq!(columns.iter().collect::<BTreeSet<_>>().len(), width);
    let mut basis = BTreeMap::<usize, Vec<i64>>::new();
    let mut pivots = vec![];
    for (i, v) in matrix.iter().enumerate() {
        let mut w = v.clone();
        for (&k, b) in &basis {
            let s = w[k];
            for j in k..width {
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
    let mut kernel = vec![];
    for f in (0..width).filter(|c| !basis.contains_key(c)) {
        let mut v = vec![0; width];
        v[f] = 1;
        for (&k, row) in basis.iter().rev() {
            v[k] = m(-(k + 1..width).map(|j| row[j] * v[j]).sum::<i64>());
        }
        assert!(
            matrix
                .iter()
                .all(|row| m(row.iter().zip(&v).map(|(a, b)| a * b).sum()) == 0)
        );
        kernel.push(json!({"free_column":f,"entries":v.iter().enumerate().filter(|&(_,x)| *x!=0).map(|(i,x)| json!([i,x])).collect::<Vec<_>>()}));
    }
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
    let row_types: Vec<_> = rows.iter().map(|&[r,t,u,dual]| { let d = u32::from(r) + 16 - dual.count_ones(); json!({"r":r,"t_mask":t,"u_mask":u,"dual_mask":dual,"raw_count":d,"t_power":i64::from(d)-5}) }).collect();
    println!(
        "{}",
        json!({"prime":P,"columns":columns,"rows":rows,"row_types":row_types,"scope":"literal necessary vstar negative rows; deficiency alone does not show membership","matrix":matrix,"rank":rank,"kernel":kernel,"minor_rows":pivots,"minor_columns":pcs,"det_mod":det,"parent_hashes":parents,"reserve_parent_hashes":reserve_parents})
    );
}
