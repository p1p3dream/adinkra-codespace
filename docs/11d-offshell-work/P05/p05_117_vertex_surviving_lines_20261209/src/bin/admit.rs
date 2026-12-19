use serde_json::{json, Value as V};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap as M, BTreeSet},
    env,
    fmt::Write as _,
    fs,
    path::Path,
};
const P: i64 = 65521;
fn h(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn read(p: &Path) -> (String, V) {
    let b = fs::read(p).unwrap();
    (h(&b), serde_json::from_slice(&b).unwrap())
}
fn v(x: &V) -> Vec<i64> {
    serde_json::from_value(x.clone()).unwrap()
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 4);
    let p = Path::new(&a[1]);
    let out = Path::new(&a[2]);
    let temp = Path::new(&a[3]);
    let mut rpts = vec![];
    for (n, stems) in [
        (
            91960,
            vec!["p05_117_91960_boost3_poles_20261209/receipts/joined170.json"],
        ),
        (
            181545,
            vec![
                "p05_117_fourth_excited84_rotated_boost_20261209/receipts/joined-272.json",
                "p05_117_181545_boost4_partial_20261209/joined.json",
            ],
        ),
    ] {
        let (kh, k) = read(&p.join(format!(
            "p05_117_91960_181545_independent_audit_20261209/joined-{n}.json"
        )));
        assert_eq!(
            kh,
            if n == 91960 {
                "31fcc3ee3fe3d273bd9a42c998bf28d7689601b7755517d1c0fccd9370ee297d"
            } else {
                "5a3d1e296ffbb14b5d36cd3b0c554dee61a0e98848dd42295408e7cbd8deca8a"
            }
        );
        let xs = v(&k["kernel_free_col_and_dense_vector"][0][1]);
        assert_eq!(xs.last(), Some(&1));
        let columns = k["columns"].as_array().unwrap();
        assert_eq!(columns.len(), xs.len());
        let labels: M<_, _> = columns
            .iter()
            .zip(&xs)
            .map(|(c, &v)| (c.as_str().unwrap(), v))
            .collect();
        assert_eq!(labels.len(), xs.len());
        let mut joint = M::new();
        let mut parents = Vec::new();
        for stem in stems {
            let (ph, j) = read(&p.join(stem));
            parents.push((stem, ph));
            assert_eq!(j["prime"], P);
            assert_eq!(j["columns"], k["columns"]);
            let rows = j[if n == 91960 { "row_keys" } else { "row_types" }]
                .as_array()
                .unwrap();
            let mat = j["matrix"].as_array().unwrap();
            assert_eq!(rows.len(), mat.len());
            for (key, row) in rows.iter().zip(mat) {
                let z = v(row);
                assert_eq!(z.len(), xs.len());
                assert_eq!(z.iter().zip(&xs).map(|(a, b)| a * b).sum::<i64>() % P, 0);
                let row_key = key.to_string();
                if let Some(old) = joint.insert(row_key, z.clone()) {
                    assert_eq!(old, z);
                }
            }
        }
        let nr = joint.len();
        assert_eq!(nr, if n == 91960 { 170 } else { 288 });
        let mut pivot = M::<usize, Vec<i64>>::new();
        for mut z in joint.into_values() {
            for (&i, p) in &pivot {
                let x = z[i];
                for j in i..z.len() {
                    z[j] = (z[j] - x * p[j]).rem_euclid(P)
                }
            }
            if let Some(i) = z.iter().position(|&v| v != 0) {
                let (mut m, mut x, mut b) = (P - 2, z[i], 1);
                while m > 0 {
                    if m % 2 == 1 {
                        b = b * x % P
                    }
                    x = x * x % P;
                    m /= 2;
                }
                assert_eq!(b * z[i] % P, 1);
                for q in &mut z {
                    *q = *q * b % P
                }
                pivot.insert(i, z);
            }
        }
        assert_eq!(pivot.len() + 1, xs.len());
        let mut rpt = json!({"summand":n,"parents":parents,"kernel_sha":kh,"prime":P,"rows":nr,"columns":xs.len(),"rank":pivot.len(),"all_kernel_dots_zero":true});
        if n == 181545 {
            let mut grades = vec![];
            for j in [1, 3, 5, 7] {
                let leaf =
                    format!("p05_117_fourth_excited84_native_20261209/receipts/j{j}-inverse.json");
                let (ih, inv) = read(&p.join(&leaf));
                let r = &inv["results"][0];
                assert_eq!(r["full_inverse_pass"], true);
                let b = fs::read(temp.join(format!("transport/j{j}/transport.tsv"))).unwrap();
                let th = h(&b);
                assert_eq!(th, r["production_transport_sha"]);
                let mut sum = M::<(i8, u16, u8, i8), i64>::new();
                let mut seen = BTreeSet::new();
                let mut lines = std::str::from_utf8(&b).unwrap().lines();
                assert_eq!(
                    lines.next(),
                    Some("map_id\tepsilon\tpair_mask\tw\tderivative\tcoefficient_mod_65521")
                );
                let mut count = 0;
                for l in lines {
                    let f: Vec<_> = l.split('\t').collect();
                    assert_eq!(f.len(), 6);
                    let id = f[0];
                    let s = labels[id];
                    seen.insert(id);
                    let k = (
                        f[1].parse().unwrap(),
                        f[2].parse().unwrap(),
                        f[3].parse().unwrap(),
                        f[4].parse().unwrap(),
                    );
                    let t: i64 = f[5].parse().unwrap();
                    assert!((0..P).contains(&t));
                    let z = sum.entry(k).or_default();
                    *z = (*z + t * s) % P;
                    count += 1;
                }
                assert_eq!(
                    seen.len(),
                    labels
                        .keys()
                        .filter(|s| s.starts_with(&format!("j{j}-")))
                        .count()
                );
                sum.retain(|_, v| *v != 0);
                let mut s = String::new();
                for ((e, m, w, d), z) in &sum {
                    writeln!(s, "{e}\t{m}\t{w}\t{d}\t{z}").unwrap();
                }
                fs::write(out.join(format!("181545-frozen-j{j}.tsv")), &s).unwrap();
                grades.push(json!({"j":j,"inverse_sha":ih,"transport_sha":th,"inputs":count,"columns":seen.len(),"combined":sum.len(),"frozen_sha":h(s.as_bytes())}));
            }
            rpt["transport_compression"] = json!(grades);
        }
        rpts.push(rpt);
    }
    let z = json!({"scope":"typed union of pole constraints and compression of the 181545 marked source over the stated prime only; no new physical read or characteristic-zero promotion","results":rpts});
    let s = serde_json::to_string_pretty(&z).unwrap() + "\n";
    fs::write(out.join("admitted.json"), s).unwrap();
}
