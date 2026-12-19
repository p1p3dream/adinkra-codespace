use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::fs;
fn h(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    let b = fs::read(&a[1]).unwrap();
    assert_eq!(
        h(&b),
        "0b9444a71796ad9a9f6709fd49b50610582f5ea267baf248fd461860e78c2389"
    );
    let v: Value = serde_json::from_slice(&b).unwrap();
    let m: Vec<Vec<u64>> =
        serde_json::from_value(v["triangular_response_rows0_to7"].clone()).unwrap();
    let f: Vec<u64> = serde_json::from_value(v["row7_beta7_in_raw_b0_to7"].clone()).unwrap();
    let q = 65521;
    for i in 0..8 {
        let dot = (0..8)
            .map(|j| f[j] * m[j].get(i).unwrap_or(&0))
            .sum::<u64>()
            % q;
        assert_eq!(dot, (i == 7) as u64)
    }
    if a.len() == 2 {
        return;
    }
    let x = fs::read(&a[2]).unwrap();
    let t: Value = serde_json::from_slice(&x).unwrap();
    let s = t["verified_physical_scalar_mod_65521"].as_u64().unwrap();
    assert!(s < q && v["raw_b7"].is_null());
    assert_eq!(t["production_keys_verified"], 64962);
    let out = json!({"template_sha":h(&b),"root_verification_sha":h(&x),"tuple":v["tuple"],"column":15,"ell_order":-2,"prime":q,"b7":s,"b0_to_b6":[null,null,null,null,null,null,null],"beta7_known_constant":s*f[7]%q,"beta7_coefficients_on_unknown_b0_to6":&f[..7],"beta7":null,"triangular_prefix":0,"rank_verified":14});
    println!("{}", serde_json::to_string_pretty(&out).unwrap());
}
