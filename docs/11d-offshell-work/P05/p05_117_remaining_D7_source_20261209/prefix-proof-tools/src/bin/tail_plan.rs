// Source-only suffix plan: symbolic weights are not measured responses.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs};
const P: u64 = 65521;
fn read(p: &str, h: &str) -> Value {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    serde_json::from_slice(&b).unwrap()
}
fn vec(v: &Value) -> Vec<u64> {
    serde_json::from_value(v.clone()).unwrap()
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3);
    let f = read(
        &a[1],
        "850e30aee3c4fae51a9bec4cb1c585691129d5b24e18ec7bf896208bb4229d6c",
    );
    let l = read(
        &a[2],
        "33b6d209e508037adaf09b8c02bfa90ec5a4ee679a8f6ad71e7bff41939d9693",
    );
    let b = vec(&l["beta_vector"]);
    assert_eq!(b.len(), 10);
    let w: Vec<Vec<u64>> = f["monic_basis"]
        .as_array()
        .unwrap()
        .iter()
        .map(vec)
        .collect();
    let source = |v: &[u64]| -> Vec<u64> {
        (0..13)
            .map(|i| (0..v.len()).map(|j| v[j] * w[j][i]).sum::<u64>() % P)
            .collect()
    };
    let base = source(&b);
    assert_eq!(base, vec(&l["row10_lower_original_weights"]));
    let raw = [64833u64, 14295, 50762];
    let mut out = vec![];
    for i in 10..13 {
        let row = &f["rows"][i];
        let d = row["diagonal"].as_u64().unwrap();
        let inv = row["inverse"].as_u64().unwrap();
        assert_eq!(d * inv % P, 1);
        let increments: Vec<_> = (10..i)
            .map(|j| json!({"beta_index":j,"old_weights":w[j]}))
            .collect();
        out.push(json!({"row":i,"raw":raw[i-10],"known_base_old_weights":base,"add_these_monic_terms":increments,"diagonal":d,"inverse":inv}));
    }
    println!("{}",serde_json::to_string_pretty(&json!({"field":P,"scope":"symbolic lower weights only, not new observations","rule":"beta_i=(raw_i-lower_i)*inverse_i","rows":out})).unwrap());
}
