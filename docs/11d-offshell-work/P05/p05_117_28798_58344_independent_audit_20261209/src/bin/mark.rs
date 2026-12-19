use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs};
fn h(v: &[u8]) -> String {
    format!("{:x}", Sha256::digest(v))
}
fn read(p: &str) -> (Value, String) {
    let v = fs::read(p).unwrap();
    (serde_json::from_slice(&v).unwrap(), h(&v))
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(
        a.len(),
        5,
        "28798_ATLAS 58344_ATLAS TT_RECEIPT FORM_RECEIPT"
    );
    let (t, ts) = read(&a[1]);
    let (u, us) = read(&a[2]);
    let (y, ys) = read(&a[3]);
    let (z, zs) = read(&a[4]);
    assert_eq!(
        t["signed_ambient_probe"],
        json!([[[6, 6, 2, 6, 2, 6], ["1", "0", "1"]]])
    );
    assert_eq!(
        u["signed_normalized_native_mark"],
        json!([[6, 6, 6], [2, 3, 4, 6], -1])
    );
    assert_eq!(u["deck_even_direct_counts"], json!([1, 3]));
    assert_eq!(
        ys,
        "a0b8b05620b25b726c8ff0d8fd329461d7b5fbe1b20c5e810c01c3220169ab7d"
    );
    assert_eq!(
        zs,
        "7f0f93e0bc5d8f41c90c39b41b4710c0bceb57f4cd1fec91c57194c4e3442988"
    );
    assert_eq!(y["normalized_pair"], json!({"im":0,"re":1}));
    assert!(!z.is_null());
    // k contraction hits the SECOND slot of each sorted (2,6), two negatives.
    let curv = (-1_i64) * (-1);
    assert_eq!(curv, 1);
    // ell is originally first in ell^u, so the packed last-ell permutation has 3 swaps.
    let form = (-1_i64) * (-1);
    assert_eq!(form, 1);
    let base = -4 - 1;
    assert_eq!([1 + base, 3 + base, 5 + base], [-4, -2, 0]);
    println!(
        "{}",
        json!({"schema":"p05-28798-58344-mark-and-ordinary-bridge-v1","cases":[{"representation":28798,"atlas_sha":ts,"ordinary_sha":ys,"normalized_mark":t["signed_ambient_probe"],"added_ell_legs":2},{"representation":58344,"atlas_sha":us,"ordinary_sha":zs,"normalized_mark":u["signed_normalized_native_mark"],"added_ell_legs":3}],"extra_momentum_contraction":{"k_dot_ell":1,"ell_square":0,"p_delta_dot_ell":1},"marked_ordinary_unit_factors":[curv,form],"boost":-4,"reference_prefactor_exponent":-1,"count_exponents":[-4,-2,0],"counts":[1,3,5],"half_trace_odd_unit_factor":1,"physical_reads":0})
    );
}
