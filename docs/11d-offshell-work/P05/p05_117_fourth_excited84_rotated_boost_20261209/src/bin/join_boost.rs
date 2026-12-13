use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
};
const Q: i64 = 65521;
fn m(x: i64) -> i64 {
    x.rem_euclid(Q)
}
fn inv(mut x: i64) -> i64 {
    let (mut b, mut z) = (Q - 2, 1);
    while b > 0 {
        if b & 1 == 1 {
            z = m(z * x);
        }
        x = m(x * x);
        b >>= 1;
    }
    z
}
fn sha(x: &[u8]) -> String {
    format!("{:x}", Sha256::digest(x))
}
fn main() {
    let p: Vec<_> = std::env::args().collect();
    assert_eq!(p.len(), 7);
    let c = fs::read(&p[1]).unwrap();
    let hash = sha(&c);
    assert_eq!(
        hash,
        "333f5ffa2f306f2e02d0c8c0143483ae463463923746afa968c88fb92127190a"
    );
    let d: Value = serde_json::from_slice(&c).unwrap();
    assert_eq!(d["rank"], 89);
    let cols: Vec<String> = serde_json::from_value(d["columns"].clone()).unwrap();
    let mut rows: Vec<[u16; 4]> = serde_json::from_value(d["rows"].clone()).unwrap();
    let mut matrix: Vec<Vec<i64>> = serde_json::from_value(d["matrix"].clone()).unwrap();
    assert_eq!((rows.len(), cols.len()), (248,90));
    let mut next = None;
    let mut mat = vec![vec![]; 24];
    let mut start = 0;
    let mut parents = vec![];
    for (path, width) in p[3..].iter().zip([4, 16, 30, 40]) {
        let b = fs::read(path).unwrap();
        parents.push(sha(&b));
        let q: Value = serde_json::from_slice(&b).unwrap();
        assert_eq!(q["prime"], Q);
        assert_eq!(
            q["sites_sha"],
            "5f16f5fd3b3fa5289e5dfe6acd941c2b75c5f1c879c1b0b606acf4a44328d511"
        );
        let tag: Vec<String> = serde_json::from_value(q["columns"].clone()).unwrap();
        assert_eq!(tag, &cols[start..start + width]);
        start += width;
        let r: Vec<[u16; 4]> = serde_json::from_value(q["rows"].clone()).unwrap();
        assert_eq!(r.len(), 24);
        assert!(
            r.iter()
                .all(|z| z[3] == 65535 && [0,2].contains(&z[0]) && !rows.contains(z))
        );
        if let Some(old) = &next {
            assert_eq!(&r, old)
        } else {
            next = Some(r);
        }
        let z: Vec<Vec<i64>> = serde_json::from_value(q["matrix"].clone()).unwrap();
        assert_eq!(z.len(), 24);
        for (to, from) in mat.iter_mut().zip(z) {
            assert_eq!(from.len(), width);
            to.extend(from);
        }
    }
    rows.extend(next.unwrap());
    assert_eq!(rows.iter().collect::<BTreeSet<_>>().len(),272);
    matrix.extend(mat);
    let mut gauss = BTreeMap::<usize, Vec<i64>>::new();
    let mut piv = vec![];
    for (i, row) in matrix.iter().enumerate() {
        let mut z = row.clone();
        for (&k, b) in &gauss {
            let x = z[k];
            for j in k..90 {
                z[j] = m(z[j] - x * b[j]);
            }
        }
        if let Some(k) = z.iter().position(|x| *x != 0) {
            let v = inv(z[k]);
            for t in &mut z {
                *t = m(*t * v);
            }
            gauss.insert(k, z);
            piv.push(i);
        }
    }
    let pcs: Vec<_> = gauss.keys().copied().collect();
    let rank = piv.len();
    let mut a: Vec<Vec<i64>> = piv
        .iter()
        .map(|&i| pcs.iter().map(|&j| matrix[i][j]).collect())
        .collect();
    let mut det = 1;
    for j in 0..rank {
        let i = (j..rank).find(|&i| a[i][j] != 0).unwrap();
        if i != j {
            a.swap(i, j);
            det = -det;
        }
        let p = a[j][j];
        det = m(det * p);
        let v = inv(p);
        for i in j + 1..rank {
            let x = m(v * a[i][j]);
            for k in j..rank {
                a[i][k] = m(a[i][k] - x * a[j][k]);
            }
        }
    }
    let row_types:Vec<_>=rows.iter().enumerate().map(|(i,&[r,t,u,b])|{let d=u32::from(r)+16-b.count_ones();let mu=if i<192{-5}else if i<224{-4}else if i<248{-3}else{-4};json!({"r":r,"t_mask":t,"u_mask":u,"dual_mask":b,"boost":mu,"raw_count":d,"t_power":i64::from(d)+mu})}).collect();
    let ker = fs::read(&p[2]).unwrap();
    assert_eq!(
        sha(&ker),
        "3eb5ce7d58de0bf2b8dfd734a6b7726158d3b7d3e933ede14057a07e875d4aa0"
    );
    let k: Value = serde_json::from_slice(&ker).unwrap();
    let residual = k["kernel"][0]["entries"].as_array().unwrap();
    let residual_dots: Vec<i64> = matrix[248..]
        .iter()
        .map(|row| {
            m(residual
                .iter()
                .map(|p| row[p[0].as_u64().unwrap() as usize] * p[1].as_i64().unwrap())
                .sum())
        })
        .collect();
    println!(
        "{}",
        json!({"prime":Q,"columns":cols,"rows":rows,"row_types":row_types,"matrix":matrix,"rank":rank,"minor_rows":piv,"minor_columns":pcs,"det_mod":det,"prior_sha":hash,"boost_parents":parents,"prior_kernel_dots_on_boost":residual_dots})
    );
}
