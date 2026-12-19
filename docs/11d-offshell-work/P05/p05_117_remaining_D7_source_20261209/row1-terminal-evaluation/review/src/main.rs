// Verify and extend the retained prefix in the archived monic basis.
// Inputs are sealed files only. No terminal or seed is opened.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs};
const P: u64 = 65521;
fn pin(path: &str, expected: &str) -> Value {
    let b = fs::read(path).unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&b)),
        expected,
        "digest mismatch: {path}"
    );
    serde_json::from_slice(&b).unwrap()
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(
        a.len(),
        9,
        "template previous producer producer_hash audit audit_hash terms_review terms_review_hash"
    );
    let t = pin(
        &a[1],
        "0b9444a71796ad9a9f6709fd49b50610582f5ea267baf248fd461860e78c2389",
    );
    let prev = pin(
        &a[2],
        "8cfeacb354c5de582131eda23c810823295ea5bc006f00bcd3911eb7ce8cff3a",
    );
    let r = pin(&a[3], &a[4]);
    let v = pin(&a[5], &a[6]);
    let rr = pin(&a[7], &a[8]);
    assert_ne!(a[4], a[6]);
    for f in [&r, &v] {
        assert_eq!(f["prime"], P);
        assert_eq!(f["tuple"], json!([2, 192, 22, 65534]));
        assert_eq!(f["ell_order"], -2);
        assert_eq!(f["additional_scale"], 1);
    }
    for name in ["ward_merge_receipt_sha", "stencil_receipt_sha", "terms_sha"] {
        assert!(r[name].as_str().is_some_and(|s| s.len() == 64));
        assert_eq!(r[name], v[name]);
    }
    assert_eq!(v["receipt_sha"], a[4]);
    assert_eq!(rr["receipt_sha"], a[4]);
    let b1 = r["normalized_ell"].as_u64().unwrap();
    assert!(b1 < P);
    assert_eq!(v["signed"], b1);
    assert_eq!(rr["signed"], b1);
    assert_eq!(prev["accepted_prefix_length"], 1);
    assert_eq!(prev["row0_after_subtraction"], 0);
    let m: Vec<Vec<u64>> =
        serde_json::from_value(t["triangular_response_rows0_to7"].clone()).unwrap();
    let b0 = prev["b0"].as_u64().unwrap();
    let p0 = prev["beta0"].as_u64().unwrap();
    assert_eq!(p0 * m[0][0] % P, b0);
    let lo = m[1][0] * p0 % P;
    assert_eq!(lo, 10549);
    assert_eq!(prev["next_row1_old_response"], lo);
    let inv = prev["next_diagonal_inverse"].as_u64().unwrap();
    assert_eq!(inv * m[1][1] % P, 1);
    let p1 = (b1 + P - lo) % P * inv % P;
    let resp = |i: usize| (p0 * m[i][0] + p1 * m[i][1]) % P;
    assert_eq!([resp(0), resp(1)], [b0, b1]);
    let weights: Vec<u64> = serde_json::from_value(t["row7_beta7_in_raw_b0_to7"].clone()).unwrap();
    let upper = (prev["beta7_constant_after_b0_and_b7"].as_u64().unwrap() + weights[1] * b1) % P;
    let w: Vec<Vec<u64>> = serde_json::from_value(t["monic_W0_to_W7"].clone()).unwrap();
    let add = (0..13)
        .map(|i| (P - (p0 * w[0][i] + p1 * w[1][i]) % P) % P)
        .collect::<Vec<_>>();
    let inv2 = (1..P).find(|x| x * m[2][2] % P == 1).unwrap();
    println!("{}",serde_json::to_string_pretty(&json!({"column":15,"prime":P,"ell_order":-2,"accepted_prefix_length":2,"raw":[b0,b1],"beta_in_monic_basis":[p0,p1],"row1_lower":lo,"residuals":[0,0],"original_basis_additive_adjustment_to_date":add,"preserved_raw_b7":prev["preserved_b7"],"beta7":null,"beta7_constant_after_b0_b1_b7":upper,"beta7_weights_for_b2_through_b6":weights[2..7],"next_index":2,"b2":null,"row2_lower":resp(2),"row2_inverse_diagonal":inv2,"producer_sha":a[4],"audit_sha":a[6],"term_check_sha":a[8],"rank_lower_bound":14})).unwrap());
}
