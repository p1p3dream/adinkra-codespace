// Final arithmetic gate. Only accepts the audited, signed Schur functional, never a target witness.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{fs, path::Path};
const P: u64 = 65521;
fn h(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn pin(path: &Path, sha: &str) -> Value {
    let b = fs::read(path).unwrap();
    assert_eq!(h(&b), sha);
    serde_json::from_slice(&b).unwrap()
}
fn n(x: &Value) -> u64 {
    x.as_u64().unwrap()
}
fn calc(left: u64, d: u64) -> u64 {
    assert!(left < P && d < P);
    left * d % P
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(
        a.len(),
        5,
        "minor P05_DIR ADMITTED_JOINT_AUDIT AUDIT_DIGEST FROZEN_DIGEST"
    );
    let p = Path::new(&a[1]);
    let f = &a[4];
    assert_eq!(
        f,
        "b12ca6fd9e9388b34c9739e3febca50355346f7ce8d9ba113457d269d2d0dcf6"
    );
    let retained=pin(&p.join("p05_117_remaining_D7_source_20261209/retained-parallel-evaluation/ledger/frozen-13.json"),f);
    assert_eq!(retained["retained"], 13);
    let checks = retained["checks_index_raw_lower_diagonal_beta_residual"]
        .as_array()
        .unwrap();
    assert_eq!(checks.len(), 13);
    let mut leading = 1;
    for (i, v) in checks.iter().enumerate() {
        assert_eq!(n(&v[0]), i as u64);
        assert_eq!(v[5], 0);
        assert_eq!((n(&v[2]) + n(&v[3]) * n(&v[4])) % P, n(&v[1]));
        leading = calc(leading, n(&v[3]));
    }
    assert_eq!(leading, 61590);
    let prior = pin(
        &p.join("p05_117_c35_five_row_prefix_20261209/site1401/verified.json"),
        "d8b2ca096dd803f1c8b446a939643885db737838c0675761761c56a9faedb42f",
    );
    assert_eq!(prior["signed_normalized_response"], 841);
    assert_eq!(prior["appended_minor"], calc(leading, 841));
    assert_eq!(prior["site"], json!([1, 120, 30, 32703]));
    let j = pin(Path::new(&a[2]), &a[3]);
    assert_eq!(j["formula"], "841*g(t)-h(t)*g(s)");
    assert_eq!(j["kind"], "audited-normalized-Schur-functional");
    assert_eq!(j["prefix_sha"], f.as_str());
    assert_eq!(j["prime"], P);
    assert_eq!(j["s"], prior["site"]);
    assert_eq!(j["t"], json!([1, 180, 30, 49023]));
    assert_eq!(j["extra_scale"], 1);
    assert_eq!(j["all_terms_verified"], true);
    assert_eq!(j["h_t_verified"], true);
    assert_eq!(j["witness_values_used"], false);
    for k in [
        "h_t_audit_sha",
        "combined_stencil_sha",
        "independent_term_audit_sha",
    ] {
        let s = j[k].as_str().unwrap();
        assert!(s.len() == 64 && s.bytes().all(|b| b.is_ascii_hexdigit()));
    }
    let d = n(&j["signed_schur"]);
    let final_value = calc(leading, d);
    println!("{}",serde_json::to_string_pretty(&json!({"scope":"selected necessary pole conditions; no kinetic or general irreducibility claim","prime":P,"leading":leading,"two_row_residual":d,"selected_minor":final_value,"rank_lower_bound":if final_value==0{14}else{15},"nonzero_good_prime_minor":final_value!=0,"audit_sha":a[3],"prefix_sha":f})).unwrap());
}
#[test]
fn zero_is_inconclusive_and_sign_is_retained() {
    assert_eq!(calc(61590, 0), 0);
    assert_eq!(calc(61590, 841), 35600);
    assert_eq!(calc(61590, P - 1), 3931);
}
