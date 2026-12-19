use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;
const P: i64 = 65521;
fn read(p: &str, h: &str) -> Value {
    let b = std::fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    serde_json::from_slice(&b).unwrap()
}
fn residue(a: &str) -> i64 {
    let n = a.trim_start_matches('-').bytes().fold(0, |v, b| {
        assert!(b.is_ascii_digit());
        (10 * v + i64::from(b - b'0')) % P
    });
    (if a.starts_with('-') { -n } else { n }).rem_euclid(P)
}
fn inv(mut a: i64) -> i64 {
    assert_ne!(a, 0);
    let mut n = P - 2;
    let mut b = 1;
    while n > 0 {
        if n & 1 == 1 {
            b = (a * b) % P;
        }
        a = (a * a) % P;
        n >>= 1;
    }
    b
}
fn take(x: &Value) -> &str {
    x.as_str().unwrap()
}
fn frac(a: &str, b: &str) -> i64 {
    residue(a) * inv(residue(b)) % P
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 3);
    let bp = "0f6d44b813af3732d85f8192c930a841551656a45b91cd51d738ba1c023425f9";
    let dp = "0888fa2a2f46c2c59df1107c5469dd06f98411f3d5e5c99109a2fb86d77ed0da";
    let b = read(&a[1], bp);
    let d = read(&a[2], dp);
    assert_eq!(d["arity"], 73);
    assert_eq!(d["normalized_class_dot"], 1);
    let f = d["literal_read"].as_array().unwrap();
    assert_eq!(f.len(), 44);
    let mut seen = BTreeSet::new();
    for x in f {
        let r = x[0].as_u64().unwrap();
        let u = x[1].as_u64().unwrap();
        let m = x[2].as_u64().unwrap();
        assert!(r <= 4 && u < 256 && m < 65536 && r + 16 - u64::from(m.count_ones()) == 5);
        assert!(seen.insert((r, u, m)));
        assert_eq!(frac(take(&x[3]), take(&x[4])), x[5].as_i64().unwrap());
    }
    let mut bundled = vec![];
    for d in [44, 84] {
        let mut terms = vec![];
        let mut words = vec![];
        let mut unique = BTreeSet::new();
        let rows = b["rows"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|x| x["dimension"] == d)
            .collect::<Vec<_>>();
        assert_eq!(rows.len(), d as usize);
        for (i, q) in rows.into_iter().enumerate() {
            let w: Vec<usize> =
                serde_json::from_value(q["chronological_lowering"].clone()).unwrap();
            assert!(unique.insert(w.clone()));
            words.push(w);
            for t in q["left_dual"].as_array().unwrap() {
                let a = take(&t[1][0]);
                let bd = take(&t[1][1]);
                for (j, f) in f.iter().enumerate() {
                    let val = frac(a, bd) * f[5].as_i64().unwrap() % P * inv(d) % P;
                    assert_ne!(val, 0);
                    // Exact coefficient is (dual numerator * detector numerator) / (dual denominator * detector denominator * d).
                    terms.push(json!([i, j, t[0], a, bd, val]));
                }
            }
        }
        for w in &words {
            if !w.is_empty() {
                assert!(unique.contains(&w[..w.len() - 1]));
            }
        }
        assert_eq!(terms.len(), if d == 44 { 5016 } else { 7744 });
        bundled.push(json!({"dimension":d,"left_highest":if d==44{0}else{192},"words":words,"raw_leaf_terms":terms,"distinct_nonidentity_compact_actions":d-1}));
    }
    println!(
        "{}",
        json!({"schema":"p05-marked-to-normalized-morita-scalar-v1","bridge_sha":bp,"detector_sha":dp,"normalized_class_sha":d["normalized_class_sha"],"boundaries_checked":73,"detector_frame":f,"word_order":"ascending index references chronological root list; apply each listed root (4 times archived generator) on complete polynomial cochain before next; adjoint reverses iteration","leaf_schema":["word_id","detector_row_id","t","dual_num","dual_den","normalized_residue"],"exact_leaf":"multiply dual_num/dual_den by detector row exact coefficient and divide by compact dimension, then apply to the (r,t,u,dual_mask) entry evaluated at the detector point AFTER full word transport","targets":bundled,"scope":"formal contraction; no seed, candidate or physical evaluation"})
    );
}
