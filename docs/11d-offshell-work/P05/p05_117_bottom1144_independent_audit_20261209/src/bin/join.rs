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
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 4, "PRODUCER_JOIN NUMERIC_DIR SOURCE_ADMISSION");
    let (j, sha) = input(Path::new(&a[1]));
    assert_eq!(j["prime"], P);
    assert_eq!(j["rank"], 20);
    let (stage, stage_sha) = input(Path::new(&a[3]));
    assert_eq!(stage["schema"], "p05-1144-independent-source-admission-v1");
    let rows = &j["rows"];
    let gs = [(1, 2), (3, 5), (5, 6), (7, 7)];
    let mut mat = vec![Vec::<i64>::new(); rows.as_array().unwrap().len()];
    let mut names = vec![];
    let mut pins = vec![];
    for (g, n) in gs {
        let base = Path::new(&a[2]).join(format!("j{g}"));
        let (v, sha) = input(&base.join("receipt.json"));
        assert_eq!(v["schema"], "p05-1144-independent-signed-numeric-v1");
        assert_eq!(&v["rows"], rows);
        let sc = stage["cases"]
            .as_array()
            .unwrap()
            .iter()
            .find(|x| x["degree"] == g)
            .unwrap();
        assert_eq!(v["producer_sha"], sc["matrix_sha"]);
        assert_eq!(v["transport_sha"], sc["transport_sha"]);
        assert_eq!(v["columns"], sc["basis_ids"]);
        let c: Vec<String> = serde_json::from_value(v["columns"].clone()).unwrap();
        assert_eq!(c.len(), n);
        assert!(c.iter().all(|x| x.starts_with(&format!("j{g}-"))));
        names.extend(c);
        let w: Vec<Vec<i64>> = serde_json::from_value(v["matrix"].clone()).unwrap();
        assert_eq!(w.len(), mat.len());
        for (r, x) in mat.iter_mut().zip(&w) {
            assert_eq!(x.len(), n);
            assert!(x.iter().all(|v| (0..P).contains(v)));
            r.extend_from_slice(x);
        }
        let proof = v["stencils"].as_array().unwrap();
        assert_eq!(proof.len(), n * mat.len());
        for (i, s) in proof.iter().enumerate() {
            assert_eq!(s["row"], i / n);
            assert_eq!(s["col"], i % n);
            assert_eq!(s["signed"], w[i / n][i % n]);
            let b = fs::read(base.join(s["path"].as_str().unwrap())).unwrap();
            assert_eq!(s["weight_sha"], h(&b));
            assert_eq!(s["weights"], b.len() / 6);
        }
        pins.push(json!([g, sha, v["producer_sha"], v["transport_sha"]]));
    }
    assert_eq!(j["columns"], json!(names));
    assert_eq!(j["matrix"], json!(mat));
    let ri: Vec<usize> = serde_json::from_value(j["minor_rows"].clone()).unwrap();
    let ci: Vec<usize> = serde_json::from_value(j["minor_columns"].clone()).unwrap();
    assert_eq!(
        ri,
        [
            0, 1, 4, 5, 6, 7, 9, 10, 11, 14, 15, 16, 18, 19, 20, 21, 22, 23, 29, 36
        ]
    );
    assert_eq!(ci, (0..20).collect::<Vec<_>>());
    let minor: Vec<Vec<i64>> = ri.iter().map(|&i| mat[i].clone()).collect();
    let (d, c) = determinant(&minor);
    let dd = (((&d % P) + P) % P).to_string().parse::<i64>().unwrap();
    assert_eq!(j["det_mod"], dd);
    assert_eq!(dd, 29034);
    println!(
        "{}",
        json!({"schema":"p05-1144-complete-independent-numeric-rank-v1","producer_join_sha":sha,"source_admission_sha":stage_sha,"numeric_receipts":pins,"rows":rows,"columns":names,"row_indices":ri,"column_indices":ci,"checked_entries":mat.len()*names.len(),"integer_bareiss_exact_divisions":c,"minor_integer_det":d.to_string(),"minor_mod65521":dd,"rank":20,"scope":"independent numeric and rank audit; source identification bound separately"})
    );
}
