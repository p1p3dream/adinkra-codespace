use serde_json::{json, Value as V};
use sha2::{Digest, Sha256};
use std::{env, fs};
const P: i64 = 65521;
fn load(path: &str) -> (String, V) {
    let b = fs::read(path).unwrap();
    (
        format!("{:x}", Sha256::digest(&b)),
        serde_json::from_slice(&b).unwrap(),
    )
}
fn main() {
    let a: Vec<_> = env::args().collect();
    let (ph, p) = load(&format!("{}/plan.json", a[1]));
    let (bh, b) = load(&format!("{}/bank.json", a[1]));
    assert_eq!(p["bank_sha"], bh);
    assert_eq!(p["target"], 84);
    let (rh, r) = load(&format!("{}/receipt.json", a[2]));
    assert_eq!(
        rh,
        "f57e6e76bf3e5723c8eacaf96b498e0902f2242b8859cdc5e9986ac0e028e875"
    );
    let (th, t) = load(&format!("{}/terms.json", a[2]));
    assert_eq!(r["terms_sha"], th);
    let x = b.as_array().unwrap();
    let y = t.as_array().unwrap();
    assert_eq!(x.len(), 776);
    assert_eq!(x.len(), y.len());
    let (mut refsum, mut z, mut norm, mut ratio_ok) = (0, 0, 0, true);
    for (i, (bx, ty)) in x.iter().zip(y).enumerate() {
        assert_eq!(&bx.as_array().unwrap()[..4], &ty.as_array().unwrap()[..4]);
        let v = ty[5].as_i64().unwrap();
        let c = bx[4].as_i64().unwrap();
        let d = ty[4].as_i64().unwrap();
        assert_ne!(d, 0);
        assert_eq!(d * v % P, ty[6]);
        if i == 0 {
            let mut a = d;
            let mut n = P - 2;
            let mut b = 1;
            while n > 0 {
                if n % 2 == 1 {
                    b = b * a % P
                }
                a = a * a % P;
                n /= 2;
            }
            norm = b * c % P;
        }
        ratio_ok &= d * norm % P == c;
        refsum = (refsum + d * v) % P;
        z = (z + c * v) % P;
    }
    assert_eq!(refsum, r["signed_count5"]);
    assert_ne!(z, 0);
    let res = json!({"scope":"181545 modular ordinary count-five result on frozen line, not regularity or occurrence","prime":P,"target":84,"amp":p["amp"],"plan_sha":ph,"bank_sha":bh,"reuse_terms_sha":th,"reuse_receipt_sha":rh,"checked_key_match":776,"new_native_reads":0,"tt_reference_recontracted":refsum,"all_coefficients_proportional":ratio_ok,"first_ratio":norm,"ordinary":z});
    println!("{}", res);
}
