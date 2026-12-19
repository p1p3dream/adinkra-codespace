// Ingest authenticated terminal and audit results, without evaluating a seed.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs};
fn pin(p: &str, h: &str) -> Value {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    serde_json::from_slice(&b).unwrap()
}
fn main() {
    let a = env::args().collect::<Vec<_>>();
    assert_eq!(
        a.len(),
        8,
        "row7-prefix template raw-b0 producer digest audit-file audit-digest"
    );
    let prior = pin(
        &a[1],
        "1694b2d4be5619a531f9e7c59b4dfdd1a3aa29ab4d36878fb3a0a45adffce555",
    );
    let base = pin(
        &a[2],
        "0b9444a71796ad9a9f6709fd49b50610582f5ea267baf248fd461860e78c2389",
    );
    let b = a[3].parse::<u64>().unwrap();
    let prod = pin(&a[4], &a[5]);
    let audit = pin(&a[6], &a[7]);
    let q = 65521;
    assert!(b < q);
    assert_eq!(prod["tuple"], json!([3, 192, 24, 65535]));
    assert_eq!(prod["prime"], q);
    assert_eq!(prod["normalized_ell"], b);
    assert_eq!(prod["ell_order"], -2);
    assert_eq!(audit["signed"], b);
    assert_eq!(audit["receipt_sha"], a[5]);
    assert_ne!(a[5], a[7]);
    assert_eq!(prior["b7"], 54409);
    assert_eq!(prior["triangular_prefix"], 0);
    let mat: Vec<Vec<u64>> =
        serde_json::from_value(base["triangular_response_rows0_to7"].clone()).unwrap();
    assert_eq!(mat[0][0], 44728);
    assert_eq!(mat[0][0] * 5401 % q, 1);
    assert_eq!(mat[1][1] * 37639 % q, 1);
    assert_eq!(mat[1][0] * 5401 % q, 33641);
    let beta0 = b * 5401 % q;
    let prefix_res = (b + q - mat[0][0] * beta0 % q) % q;
    assert_eq!(prefix_res, 0);
    let coeff: Vec<u64> = serde_json::from_value(base["row7_beta7_in_raw_b0_to7"].clone()).unwrap();
    for col in 0..8 {
        assert_eq!(
            (0..8)
                .map(|r| mat[r].get(col).unwrap_or(&0) * coeff[r])
                .sum::<u64>()
                % q,
            (col == 7) as u64
        );
    }
    let b7 = 54409;
    let offset = (coeff[7] * b7 + coeff[0] * b) % q;
    println!("{}",serde_json::to_string_pretty(&json!({"source_column":15,"prime":q,"order":-2,"b0":b,"beta0":beta0,"subtract_old210_with_coefficient":beta0,"add_old210_with_coefficient":(q-beta0)%q,"row0_after_subtraction":prefix_res,"accepted_prefix_length":1,"preserved_b7":b7,"beta7_constant_after_b0_and_b7":offset,"beta7_weights_for_missing_b1_through_b6":coeff[1..7].to_vec(),"beta7":null,"b1":null,"next_row1_old_response":33641*b%q,"next_diagonal_inverse":37639,"rank":14,"producer_sha":a[5],"audit_sha":a[7]})).unwrap());
}
