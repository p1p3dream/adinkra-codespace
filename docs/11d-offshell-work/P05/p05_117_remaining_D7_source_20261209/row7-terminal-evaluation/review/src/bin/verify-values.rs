// Audit a produced evaluation, without opening the physical seed.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap as Map, fs};
const P: u64 = 65521;
fn load(p: &str, h: &str) -> Vec<[u64; 2]> {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    serde_json::from_slice(&b).unwrap()
}
fn main() {
    let a = std::env::args().collect::<Vec<_>>();
    assert_eq!(
        a.len(),
        8,
        "args: straight center expected keyvalue keyvalue_sha scalar out"
    );
    let straight = load(
        &a[1],
        "a95beff01bf36bd4043facd3e18891b2d223b9f758b4d40ad7cc5b7caaed24e2",
    );
    let center = load(
        &a[2],
        "c06d748028bea43a0eb3e70d28fd0f3fa2169842cce0a7e7adad428b5ad94b36",
    );
    let blob = fs::read(&a[4]).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&blob)), a[5]);
    let terms: Vec<[u64; 5]> = serde_json::from_slice(&blob).unwrap();
    assert!(terms.windows(2).all(|w| w[0][0] < w[1][0]));
    let weights: Map<_, _> = terms.iter().map(|v| (v[0], v[1])).collect();
    let values: Vec<[u64; 2]> = terms
        .iter()
        .map(|&[k, wt, v, c, sz]| {
            assert!(sz <= 256 && c == (wt * v) % P);
            [k, v]
        })
        .collect();
    assert_eq!(values.len(), 64962);
    let vals: Map<_, _> = values
        .iter()
        .map(|&[k, v]| {
            assert!(v < P);
            (k, v)
        })
        .collect();
    assert_eq!(vals.len(), 64962);
    let mut seen = Map::new();
    let mut moments = [0; 2];
    for (i, rows) in [straight, center].into_iter().enumerate() {
        assert_eq!(rows.len(), 32481);
        for [k, w] in rows {
            assert!((1..P).contains(&w));
            assert!(seen.insert(k, i).is_none());
            assert_eq!(weights[&k], w * [59568, 30327][i] % P);
            moments[i] = (moments[i] + vals[&k] * w) % P
        }
    }
    let scalar = (59568 * moments[0] + 30327 * moments[1]) % P;
    assert_eq!(scalar, a[6].parse::<u64>().unwrap());
    assert_eq!(seen.len(), vals.len());
    let b = fs::read(&a[3]).unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&b)),
        "64385b802c25e27f6effb998c0b49477ab956bf4928a7ee2b579c74c6f7cf2d4"
    );
    let data: Vec<[u64; 3]> = serde_json::from_slice(&b).unwrap();
    assert_eq!(data.len(), 3444);
    for [k, _, v] in data {
        assert_eq!(v, vals[&k], "archived seed-table mismatch {k}");
    }
    let result: Value = json!({"scope":"row 7 retained column 15 only","verified_physical_scalar_mod_65521":scalar,"unscaled_A_B":moments,"archive_control_values_verified":3444,"production_keys_verified":64962,"physical_seed_recomputed":false});
    fs::write(&a[7], serde_json::to_vec_pretty(&result).unwrap()).unwrap();
    println!("{result}");
}
