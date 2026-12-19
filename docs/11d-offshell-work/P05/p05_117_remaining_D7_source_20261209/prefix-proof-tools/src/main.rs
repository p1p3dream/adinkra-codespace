// Append one separately audited retained response, checking all prefix equations.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs};
fn h(d: &[u8]) -> String {
    format!("{:x}", Sha256::digest(d))
}
fn pinned(path: &str, sha: &str) -> Value {
    let data = fs::read(path).unwrap();
    assert_eq!(h(&data), sha);
    serde_json::from_slice(&data).unwrap()
}
const P: u64 = 65521;
fn main() {
    let a = env::args().collect::<Vec<_>>();
    assert_eq!(
        a.len(),
        13,
        "base prefix prefix-sha receipt sha audit sha terms-review sha source-receipt sha index"
    );
    let t = pinned(
        &a[1],
        "0b9444a71796ad9a9f6709fd49b50610582f5ea267baf248fd461860e78c2389",
    );
    let prev = pinned(&a[2], &a[3]);
    let r = pinned(&a[4], &a[5]);
    let audit = pinned(&a[6], &a[7]);
    let terms = pinned(&a[8], &a[9]);
    let source = pinned(&a[10], &a[11]);
    let i: usize = a[12].parse().unwrap();
    assert!((2..7).contains(&i));
    assert_eq!(prev["accepted_prefix_length"], i);
    assert_eq!(source["retained_index"], i);
    assert_eq!(source["column"], 15);
    assert_eq!(source["route"], "seven");
    assert_eq!(source["prefactor_mod_not_in_bank"], 17897);
    for f in [&r, &audit] {
        assert_eq!(f["tuple"], source["tuple"]);
        assert_eq!(f["prime"], P);
        assert_eq!(f["ell_order"], -2);
        assert_eq!(f["additional_scale"], 1);
    }
    for name in ["ward_merge_receipt_sha", "terms_sha", "stencil_receipt_sha"] {
        assert!(r[name].as_str().is_some_and(|x| x.len() == 64));
        assert_eq!(r[name], audit[name]);
    }
    let b = r["normalized_ell"].as_u64().unwrap();
    assert!(b < P);
    assert_ne!(a[5], a[7]);
    for f in [&audit, &terms] {
        assert_eq!(f["receipt_sha"], a[5]);
        assert_eq!(f["signed"], b);
    }
    let m: Vec<Vec<u64>> =
        serde_json::from_value(t["triangular_response_rows0_to7"].clone()).unwrap();
    let mut raw: Vec<u64> = serde_json::from_value(prev["raw"].clone()).unwrap();
    let mut beta: Vec<u64> = serde_json::from_value(prev["beta_in_monic_basis"].clone()).unwrap();
    assert_eq!(raw.len(), i);
    assert_eq!(beta.len(), i);
    assert_eq!(prev["preserved_raw_b7"], 54409);
    let dot = |row: usize, bs: &[u64]| bs.iter().zip(&m[row]).map(|(x, y)| x * y).sum::<u64>() % P;
    let lo = dot(i, &beta);
    let inv = (1..P).find(|x| x * m[i][i] % P == 1).unwrap();
    let coef = (b + P - lo) % P * inv % P;
    raw.push(b);
    beta.push(coef);
    for j in 0..=i {
        assert_eq!(raw[j], dot(j, &beta));
    }
    let w: Vec<Vec<u64>> = serde_json::from_value(t["monic_W0_to_W7"].clone()).unwrap();
    let add = (0..13)
        .map(|k| {
            (P - beta
                .iter()
                .enumerate()
                .map(|(j, v)| v * w[j][k])
                .sum::<u64>()
                % P)
                % P
        })
        .collect::<Vec<_>>();
    let l: Vec<u64> = serde_json::from_value(t["row7_beta7_in_raw_b0_to7"].clone()).unwrap();
    let upper = (l[7] * 54409 + l.iter().zip(&raw).map(|(x, y)| x * y).sum::<u64>()) % P;
    let next = i + 1;
    let nxt = dot(next, &beta);
    let ni = (1..P).find(|x| x * m[next][next] % P == 1).unwrap();
    println!("{}",serde_json::to_string_pretty(&json!({"column":15,"prime":P,"ell_order":-2,"tuple":r["tuple"],"accepted_prefix_length":i+1,"raw":raw,"beta_in_monic_basis":beta,"index":i,"lower_response":lo,"diagonal":m[i][i],"inverse":inv,"residuals":vec![0u64;i+1],"original_basis_additive_adjustment_to_date":add,"preserved_raw_b7":54409,"beta7_constant_in_known_raw_values":upper,"next_index":next,"next_lower":nxt,"next_diagonal_inverse":ni,"previous_sha":a[3],"producer_sha":a[5],"audit_sha":a[7],"root_terms_sha":a[9],"request_source_sha":a[11],"rank_lower_bound":14})).unwrap());
}
