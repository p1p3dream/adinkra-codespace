use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap as Map, fs};
fn read(path: &str, sha: &str) -> Value {
    let b = fs::read(path).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), sha);
    serde_json::from_slice(&b).unwrap()
}
fn main() {
    let a = std::env::args().collect::<Vec<_>>();
    let src = read(
        &a[1],
        "322e3b2d34b25049985f115ad5cd133bf229f90977b824745a1ec3c9d6aee050",
    );
    let ww = read(
        &a[2],
        "93bd71f88bc350ce0cc6c6160a4091b12b9ec6df9a5d4590542d29d352bb6e53",
    );
    let mut tab = Map::new();
    for x in src.as_array().unwrap() {
        let v = x
            .as_array()
            .unwrap()
            .iter()
            .map(|k| k.as_u64().unwrap())
            .collect::<Vec<_>>();
        let [r, j, t, u, w, n] = v[..] else { panic!() };
        assert!(
            r <= 4 && j < 16 && t < 256 && u < 256 && (w == 192 || w == 63) && n > 0 && n < 65521
        );
        assert!(
            tab.insert((r << 28) | (j << 24) | (t << 16) | (u << 8) | w, n)
                .is_none()
        );
    }
    assert_eq!(tab.len(), 13178);
    let mut witness = Vec::new();
    let mut counts = Map::<u64, [u64; 3]>::new();
    let mut prior = None;
    for x in ww.as_array().unwrap() {
        let k = x[0].as_u64().unwrap();
        let wt = x[1].as_u64().unwrap();
        assert!(prior.is_none_or(|p| p < k));
        prior = Some(k);
        assert!((1..65521).contains(&wt));
        let w = k & 255;
        if w != 192 && w != 63 {
            continue;
        }
        let n = tab.get(&k).copied().unwrap_or(0);
        let z = counts.entry(w).or_default();
        z[0] += 1;
        z[1] += u64::from(n != 0);
        z[2] = (z[2] + n * wt) % 65521;
        witness.push([k, wt, n]);
    }
    fs::write(&a[3], serde_json::to_vec(&witness).unwrap()).unwrap();
    println!(
        "{}",
        json!({"sample_scope":"full archived masks only; keys include independently certified zeros","counts_nonzero_weighted_sum":counts,"matched_requests":witness.len(),"stencil_rows":ww.as_array().unwrap().len(),"canonical_samples_sha":format!("{:x}",Sha256::digest(serde_json::to_vec(&witness).unwrap()))})
    );
}
