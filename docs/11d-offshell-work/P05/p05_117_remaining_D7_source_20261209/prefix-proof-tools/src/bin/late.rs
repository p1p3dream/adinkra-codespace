// Deterministic monic update from a recovered old-unit e11 and sealed raw observations.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs};
fn pin(path: &str, h: &str) -> Value {
    let b = fs::read(path).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    serde_json::from_slice(&b).unwrap()
}
fn vv(v: &Value) -> Vec<u64> {
    serde_json::from_value(v.clone()).unwrap()
}
const P: u64 = 65521;
fn dot(a: &[u64], b: &[u64]) -> u64 {
    a.iter().zip(b).map(|(u, v)| u * v).sum::<u64>() % P
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 7);
    let f = pin(
        &a[1],
        "850e30aee3c4fae51a9bec4cb1c585691129d5b24e18ec7bf896208bb4229d6c",
    );
    let old = pin(
        &a[2],
        "2799893398d3deb36a621d7d67734b7f6bd789cf28308adeeb3cfa1fc094915d",
    );
    let hit = pin(&a[3], &a[4]);
    let sp = pin(
        &a[5],
        "b3f012ee5f5302f15472fb9065f453dcbbca6243f09d33abbecd39350504dad3",
    );
    assert_eq!(sp["all_recovered"], true);
    assert_eq!(hit["missing_sha"], sp["query_sha"]);
    assert_eq!(sp["cache_manifest_sha"], hit["cache_sha"]);
    assert_eq!(sp["requested_keys"], hit["missing"]);
    assert_eq!(
        hit["stencil_sha"],
        "66536ef92596421eacbb052d31550451f57af2eabd424ed3ad71b5180c68b12b"
    );
    let e11 = (hit["signed_hit_subtotal"].as_u64().unwrap()
        + sp["recovered_weighted_subtotal"].as_u64().unwrap())
        % P;
    let mut b = (0..9)
        .map(|i| old[format!("row{i}")][format!("beta{i}")].as_u64().unwrap())
        .collect::<Vec<_>>();
    let l = &f["rows"][9];
    let part = vv(&l["monic_particular"]);
    let k = vv(&l["monic_kernel"][0]);
    let ws = f["monic_basis"]
        .as_array()
        .unwrap()
        .iter()
        .map(vv)
        .collect::<Vec<_>>();
    let coeff = |j: usize| {
        let mut t = vec![0; 13];
        t[j] = 1;
        let mut r = vec![0; 13];
        for n in (0..13).rev() {
            r[n] = t[n];
            for v in 0..13 {
                t[v] = (t[v] + P - r[n] * ws[n][v] % P) % P;
            }
        }
        r
    };
    let e = coeff(11);
    assert_eq!((dot(&e, &part), dot(&e, &k)), (0, 1));
    let point: Vec<u64> = part
        .iter()
        .zip(&k)
        .map(|(x, y)| (x + y * e11) % P)
        .collect();
    let e8 = dot(&coeff(8), &point);
    assert_eq!((13180 * e8 + 42037 * e11) % P, 55384);
    let scaled = dot(&point, &b);
    let raw = pin(
        &a[6],
        "06b9172e83d9aac67e1d484a8c4a0849ff46b51d00413199094a2f5b5201cfde",
    );
    let raw = raw["normalized_ell"].as_u64().unwrap();
    let beta = (raw + P - scaled) % P * l["inverse"].as_u64().unwrap() % P;
    b.push(beta);
    assert_eq!(raw, dot(&point, &b));
    let mut weights = vec![0; 13];
    for (j, o) in b.iter().enumerate() {
        for (i, x) in ws[j].iter().enumerate() {
            weights[i] = (weights[i] + o * x) % P;
        }
    }
    let n = &f["rows"][10];
    let x = dot(&vv(&n["monic_particular"]), &b);
    let gaps = n["monic_kernel"]
        .as_array()
        .unwrap()
        .iter()
        .map(|u| dot(&vv(u), &b))
        .collect::<Vec<_>>();
    println!("{}",serde_json::to_string_pretty(&json!({"index":9,"recovered_old_e11":e11,"inferred_old_e8":e8,"lower":scaled,"raw":raw,"beta":beta,"beta_vector":b,"row9_after_subtraction":0,"next":10,"row10_lower_original_weights":weights,"row10_particular_response":x,"row10_unresolved_pairings":gaps,"rank_lower_bound":14})).unwrap());
}
