use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::fs;
const P: i64 = 65521;
fn sha(x: &[u8]) -> String {
    format!("{:x}", Sha256::digest(x))
}
fn vals(v: &mut Value) {
    match v {
        Value::Array(x) => {
            for q in x {
                vals(q)
            }
        }
        Value::Number(n) => *n = n.as_i64().unwrap().rem_euclid(P).into(),
        _ => panic!("bad table"),
    }
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 3);
    let a0 = fs::read(&a[1]).unwrap();
    let a2 = fs::read(&a[2]).unwrap();
    let b: Value = serde_json::from_slice(&a0).unwrap();
    let mut c: Value = serde_json::from_slice(&a2).unwrap();
    assert_eq!(b["q"], P);
    assert_eq!(c["q"], P * P);
    assert_eq!(c["c"].as_i64().unwrap() % P, b["c"].as_i64().unwrap());
    for k in ["center", "gate", "primitive", "comp", "weights"] {
        vals(&mut c[k]);
        if k == "weights" {
            for rows in c[k].as_array_mut().unwrap() {
                rows.as_array_mut().unwrap().sort_by_key(|x| {
                    x.as_array()
                        .unwrap()
                        .iter()
                        .map(|n| n.as_i64().unwrap())
                        .collect::<Vec<_>>()
                });
            }
        }
        assert_eq!(c[k], b[k], "{k}");
    }
    for a in 0..45 {
        for k in ["j", "w", "right"] {
            vals(&mut c["actions"][a][k]);
            assert_eq!(c["actions"][a][k], b["actions"][a][k]);
        }
    }
    println!(
        "{}",
        json!({"base":P,"lift_modulus":P*P,"base_sha":sha(&a0),"lift_sha":sha(&a2),"exact_origin_reduces_same":true,"physical_reads":0})
    );
}
