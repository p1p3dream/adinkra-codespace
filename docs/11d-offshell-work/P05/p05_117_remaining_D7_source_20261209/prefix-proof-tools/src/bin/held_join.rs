use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
    path::Path,
};
fn sha(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn val(path: &Path) -> Value {
    serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
}
fn pin(p: &Path, hash: &Value) -> Value {
    let b = fs::read(p).unwrap();
    assert_eq!(hash.as_str().unwrap(), sha(&b));
    serde_json::from_slice(&b).unwrap()
}
fn n(x: &Value) -> u64 {
    x.as_u64().unwrap()
}
fn check(p: &Path, full: &Value) -> (Value, BTreeSet<u32>) {
    let a = val(&p.join("admitted.json"));
    assert_eq!(a["extra_scale"], 1);
    assert_eq!(a["prime"], 65521);
    assert_eq!(a["ell_order"], -2);
    let proof = pin(
        &p.join("independent-physical.json"),
        &a["independent_physical_proof_sha"],
    );
    for field in [
        "constant",
        "signed",
        "receipt_sha",
        "terms_sha",
        "full_normalized_stencil_sha",
        "residual_sha",
    ] {
        assert_eq!(proof[field], a[field]);
    }
    let _release = pin(&p.join("release.json"), &a["authorization_sha"]);
    let u = pin(&p.join("unit.json"), &a["unit_manifest_sha"]);
    assert_eq!(u["full_normalized_stencil_sha"], full["sha"]);
    assert_eq!(u["full_normalized_stencil_rows"], full["keys"]);
    let c = pin(&p.join("compression.json"), &a["compression_audit_sha"]);
    assert_eq!(c["full_query_sha"], full["sha"]);
    let r = pin(&p.join("physical-receipt.json"), &a["receipt_sha"]);
    let t: Vec<[u32; 5]> =
        serde_json::from_value(pin(&p.join("terms.json"), &a["terms_sha"])).unwrap();
    assert_eq!(r["terms_sha"], a["terms_sha"]);
    assert_eq!(c["constant"], a["constant"]);
    let z: Vec<(u32, u32)> =
        serde_json::from_value(pin(&p.join("residual.json"), &a["residual_sha"])).unwrap();
    let mut m: BTreeMap<_, _> = z.iter().copied().collect();
    assert_eq!(m.len(), z.len());
    assert_eq!(r["rows"], t.len());
    let mut keys = BTreeSet::new();
    let mut accum = 0u64;
    for [k, w, raw, prod, _] in t {
        assert_eq!(m.remove(&k), Some(w));
        assert!(keys.insert(k));
        assert!((1..65521).contains(&w) && raw < 65521);
        assert_eq!(w as u64 * raw as u64 % 65521, prod as u64);
        accum += prod as u64;
    }
    assert!(m.is_empty());
    assert_eq!(accum % 65521, n(&r["normalized_ell"]));
    assert_eq!((accum + n(&c["constant"])) % 65521, n(&a["signed"]));
    (a, keys)
}
fn main() {
    let v: Vec<_> = env::args().collect();
    let e = Path::new(&v[1]);
    let j = val(&e.join("independent-final-merge.json"));
    let (h, k) = check(&e.join("ht"), &j["ht"]);
    let (d, l) = check(&e.join("D"), &j["D"]);
    assert!(k.is_disjoint(&l));
    assert_eq!(h["signed"], j["ht_audited_value"]);
    let prior: Vec<String> = v.iter().skip(2).cloned().collect();
    for f in prior {
        let terms: Vec<[u32; 5]> = serde_json::from_slice(&fs::read(f).unwrap()).unwrap();
        assert!(
            terms
                .iter()
                .all(|r| !k.contains(&r[0]) && !l.contains(&r[0]))
        );
    }
    let digest = |p: &str| sha(&fs::read(e.join(p)).unwrap());
    println!("{}",serde_json::to_string_pretty(&json!({"formula":"841*g(t)-h(t)*g(s)","kind":"audited-normalized-Schur-functional","scope":"Signed observation on the proposed 15-column pole map; not a kinetic construction","prefix_sha":"b12ca6fd9e9388b34c9739e3febca50355346f7ce8d9ba113457d269d2d0dcf6","prime":65521,"s":[1,120,30,32703],"t":[1,180,30,49023],"extra_scale":1,"all_terms_verified":true,"h_t_verified":true,"witness_values_used":false,"h_t_audit_sha":digest("ht/admitted.json"),"combined_stencil_sha":j["D"]["sha"],"independent_term_audit_sha":digest("D/admitted.json"),"independent_merge_sha":digest("independent-final-merge.json"),"h_t":h["signed"],"h_t_missing":k.len(),"D_missing":l.len(),"signed_schur":d["signed"]})).unwrap());
}
