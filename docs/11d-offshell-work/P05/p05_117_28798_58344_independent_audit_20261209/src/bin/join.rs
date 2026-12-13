use num_bigint::BigInt;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs, path::Path};
const P: i64 = 65521;
fn h(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn input(p: &Path) -> (Value, String) {
    let b = fs::read(p).unwrap();
    (serde_json::from_slice(&b).unwrap(), h(&b))
}
fn determinant(a: &[Vec<i64>]) -> (BigInt, usize) {
    let mut a: Vec<Vec<BigInt>> = a
        .iter()
        .map(|v| v.iter().copied().map(BigInt::from).collect())
        .collect();
    let n = a.len();
    let zero = BigInt::from(0);
    let mut last = BigInt::from(1);
    let mut sign = 1;
    let mut cnt = 0;
    for i in 0..n - 1 {
        let s = (i..n).rev().find(|&j| a[j][i] != zero).unwrap();
        if s != i {
            a.swap(s, i);
            sign = -sign;
        }
        let p = a[i][i].clone();
        for k in i + 1..n {
            for j in i + 1..n {
                let zz = &a[k][j] * &p - &a[k][i] * &a[i][j];
                assert_eq!(&zz % &last, zero);
                a[k][j] = zz / &last;
                cnt += 1;
            }
            a[k][i] = zero.clone();
        }
        last = p;
    }
    (a[n - 1][n - 1].clone() * sign, cnt)
}
fn fm(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn inv(mut x: i64) -> i64 {
    assert_ne!(x, 0);
    let (mut y, mut e) = (1, P - 2);
    while e > 0 {
        if e & 1 == 1 {
            y = fm(x * y);
        }
        x = fm(x * x);
        e >>= 1;
    }
    y
}
fn rank(a: &[Vec<i64>]) -> (Vec<usize>, Vec<usize>) {
    let mut b = a.to_vec();
    let mut rr: Vec<_> = (0..b.len()).collect();
    let mut cc = vec![];
    for j in 0..b[0].len() {
        let i = cc.len();
        let Some(k) = (i..b.len()).rev().find(|&k| b[k][j] != 0) else {
            continue;
        };
        rr.swap(i, k);
        b.swap(i, k);
        let d = inv(b[i][j]);
        let w = b[i].clone();
        for v in b.iter_mut().skip(i + 1) {
            let x = fm(v[j] * d);
            if x != 0 {
                for z in j..v.len() {
                    v[z] = fm(v[z] - x * w[z]);
                }
            }
        }
        cc.push(j);
    }
    rr.truncate(cc.len());
    rr.sort_unstable();
    (rr, cc)
}
fn minor(a: &[Vec<i64>], ri: &[usize], ci: &[usize]) -> Value {
    assert_eq!(ri.len(), ci.len());
    let n = ri.len();
    if n == 0 {
        return json!({"row_indices":[],"column_indices":[],"rank":0,"minor_mod65521":1,"minor_integer_det":"1","exact_divisions":0});
    }
    let a: Vec<_> = ri
        .iter()
        .map(|&i| ci.iter().map(|&j| a[i][j]).collect())
        .collect();
    let (d, dv) = determinant(&a);
    let m = (((&d % P) + P) % P).to_string().parse::<i64>().unwrap();
    assert_ne!(m, 0);
    json!({"row_indices":ri,"column_indices":ci,"rank":n,"minor_mod65521":m,"minor_integer_det":d.to_string(),"exact_divisions":dv})
}
fn verify_weights(v: &Value, w: &[Vec<i64>], n: usize, root: &Path) {
    let proof = v["stencils"].as_array().unwrap();
    assert_eq!(proof.len(), n * w.len());
    for (i, s) in proof.iter().enumerate() {
        assert_eq!(s["row"], i / n);
        assert_eq!(s["col"], i % n);
        assert_eq!(s["signed"], w[i / n][i % n]);
        let b = fs::read(root.join(s["path"].as_str().unwrap())).unwrap();
        assert_eq!(s["weight_sha"], h(&b));
        assert_eq!(s["weights"].as_u64().unwrap() as usize * 6, b.len());
        let mut prev = None;
        for z in b.chunks_exact(6) {
            let k: [u8; 4] = z[..4].try_into().unwrap();
            let x = u16::from_le_bytes(z[4..].try_into().unwrap()) as i64;
            assert!(k[0] <= 4 && (1..P).contains(&x) && prev.is_none_or(|y| y < k));
            prev = Some(k);
        }
    }
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert!(
        (4..=6).contains(&a.len()),
        "NUMERIC_DIR PRODUCER_JOIN_OR_DASH REPRESENTATION [RESERVE_NUMERIC_DIR]"
    );
    let target = a[3].as_str();
    let grades = match target {
        "28798" => [(1, 2), (3, 8), (5, 16), (7, 22)],
        "58344" => [(1, 4), (3, 16), (5, 30), (7, 38)],
        _ => panic!("representation"),
    };
    let expect: usize = grades.iter().map(|p| p.1).sum();
    let base = Path::new(&a[1]);

    let mut rows = Value::Null;
    let mut mat = vec![];
    let mut names = vec![];
    let mut pins = vec![];
    for (g, n) in grades {
        let root = base.join(format!("j{g}"));
        let p = root.join("receipt.json");
        if !p.exists() {
            continue;
        }
        let (v, sha) = input(&p);
        assert_eq!(
            v["schema"],
            "p05-higher-odd-towers-independent-signed-numeric-v1"
        );
        assert_eq!(v["representation"], target);
        let own_rows = v["rows"].clone();
        let c: Vec<String> = serde_json::from_value(v["columns"].clone()).unwrap();
        assert_eq!(c.len(), n);
        assert!(c.iter().all(|x| x.starts_with(&format!("j{g}-"))));
        assert!(c.windows(2).all(|w| w[0] < w[1]));
        names.extend(c);
        let mut w: Vec<Vec<i64>> = serde_json::from_value(v["matrix"].clone()).unwrap();
        verify_weights(&v, &w, n, &root);
        let mut full_rows = own_rows.as_array().unwrap().clone();
        for (section, res) in a.iter().skip(4).enumerate() {
            let sub = Path::new(res).join(format!("j{g}"));
            let (other, os) = input(&sub.join("receipt.json"));
            for name in [
                "schema",
                "columns",
                "seed_sha",
                "transport_sha",
                "tables_sha",
            ] {
                assert_eq!(v[name], other[name]);
            }
            let addrows = other["rows"].as_array().unwrap();
            assert!(!addrows.is_empty());
            let mut uniq = full_rows
                .iter()
                .map(Value::to_string)
                .collect::<std::collections::BTreeSet<_>>();
            assert_eq!(uniq.len(), full_rows.len());
            for r in addrows {
                assert!(uniq.insert(r.to_string()));
                full_rows.push(r.clone());
            }
            let more: Vec<Vec<i64>> = serde_json::from_value(other["matrix"].clone()).unwrap();
            assert_eq!(more.len(), addrows.len());
            verify_weights(&other, &more, n, &sub);
            w.extend(more);
            pins.push(json!([
                g,
                os,
                other["producer_sha"],
                other["transport_sha"],
                other["positions_sha"],
                section
            ]));
        }
        if rows.is_null() {
            rows = json!(full_rows);
            mat = vec![Vec::<i64>::new(); full_rows.len()];
        }
        assert_eq!(rows, json!(full_rows));
        assert_eq!(w.len(), mat.len());
        for (r, x) in mat.iter_mut().zip(&w) {
            assert_eq!(x.len(), n);
            assert!(x.iter().all(|y| (0..P).contains(y)));
            r.extend_from_slice(x);
        }
        pins.push(json!([
            g,
            sha,
            v["producer_sha"],
            v["transport_sha"],
            v["positions_sha"]
        ]));
    }
    assert!(!names.is_empty() && !mat.is_empty());
    let (rr, cc) = rank(&mat);
    let witness = minor(&mat, &rr, &cc);
    let checked_join = if a[2] == "-" {
        Value::Null
    } else {
        let (p, sha) = input(Path::new(&a[2]));
        assert_eq!(p["prime"], P);
        assert_eq!(p["rows"], rows);
        assert_eq!(p["columns"], json!(names));
        assert_eq!(p["matrix"], json!(mat));
        assert_eq!(p["rank"], cc.len());
        let mut pp: Vec<_> = pins
            .iter()
            .filter(|v| v.as_array().unwrap().len() == 5)
            .map(|v| v[2].clone())
            .collect();

        if a.len() > 4 {
            let mut rp: Vec<_> = pins
                .iter()
                .filter(|v| v.as_array().unwrap().len() == 6)
                .collect();
            rp.sort_by_key(|v| (v[5].as_u64().unwrap(), v[0].as_u64().unwrap()));
            let r: Vec<_> = rp.into_iter().map(|v| v[2].clone()).collect();
            if p["reserve_parent_hashes"].is_null() {
                pp.extend(r);
            } else {
                assert_eq!(p["reserve_parent_hashes"], json!(r));
            }
        }

        assert_eq!(p["parent_hashes"], json!(pp));
        let rr: Vec<usize> = serde_json::from_value(p["minor_rows"].clone()).unwrap();
        let cc: Vec<usize> = serde_json::from_value(p["minor_columns"].clone()).unwrap();
        assert_eq!(rr.len(), p["rank"].as_u64().unwrap() as usize);
        assert!(rr.windows(2).all(|x| x[0] < x[1]));
        assert_eq!(cc.len(), rr.len());
        assert!(cc.windows(2).all(|x| x[0] < x[1]));
        let only_full = rr.iter().all(|&i| rows[i][3] == 65535);
        let w = minor(&mat, &rr, &cc);
        assert_eq!(p["det_mod"], w["minor_mod65521"]);
        json!({"producer_join_sha":sha,"producer_minor":w,"only_full_masks":only_full})
    };
    println!(
        "{}",
        json!({"schema":"p05-higher-odd-towers-independent-maximal-minor-v1","representation":target,"rows":rows,"columns":names,"checked_cells":mat.len()*names.len(),"expected_columns":expect,"numeric_receipts":pins,"maximal_minor":witness,"producer_join_check":checked_join,"scope":"independent signed numeric and maximal-minor audit; full-source geometry acceptance must be established separately"})
    );
}
