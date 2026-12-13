use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs, path::Path};
fn h(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn read(p: &Path) -> (Value, String) {
    let b = fs::read(p).unwrap();
    (serde_json::from_slice(&b).unwrap(), h(&b))
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 4, "NEW_ROOT PRIOR1144 PRIOR3003");
    let mut cases = vec![];
    for (rep, prior) in [("7150", &a[2]), ("15400", &a[3])] {
        let base = Path::new(&a[1]).join(rep);
        for j in [1, 3, 5, 7] {
            let b = fs::read(base.join(format!("j{j}-index.jsonl"))).unwrap();
            let mut n = 0;
            let mut m = 0;
            for line in std::str::from_utf8(&b).unwrap().lines() {
                let v: Value = serde_json::from_str(line).unwrap();
                let Some(pin) = v.get("reused_sha") else {
                    continue;
                };
                let leaf = v["file"].as_str().unwrap();
                let (mut x, hx) = read(&base.join(leaf));
                let (y, hy) = read(&Path::new(prior).join(leaf));
                assert_eq!(v["sha"], hx);
                assert_eq!(pin.as_str().unwrap(),hy);
                assert_eq!(x["reuse_parent_sha"], hy);
                assert_eq!(x["reuse_parent_character_sha"], y["character_sha"]);
                assert_ne!(x["character_sha"], y["character_sha"]);
                assert_eq!(x["schema"], "p05-new-tower-highest-v1");
                assert_eq!(x["degree"], j);
                assert_eq!(
                    x["rank"].as_u64().unwrap() + x["expected_nullity"].as_u64().unwrap(),
                    x["columns"].as_u64().unwrap()
                );
                let o = x.as_object_mut().unwrap();
                o.remove("reuse_parent_sha");
                o.remove("reuse_parent_character_sha");
                o.insert("character_sha".into(), y["character_sha"].clone());
                o.insert("schema".into(), y["schema"].clone());
                assert_eq!(x, y, "reused leaf {leaf} changed algebraic content");
                n += 1;
                m += v["maps"].as_u64().unwrap();
            }
            cases.push(json!({"representation":rep,"j":j,"index_sha":h(&b),"exact_equivalent_reused_abstract_leaves":n,"maps":m}));
        }
    }
    println!(
        "{}",
        json!({"schema":"p05-odd-towers-abstract-reuse-equality-v1","cases":cases,"scope":"exact JSON equality excluding declared schema/character provenance; neither vstar atlas nor physical value reused","physical_reads":0})
    );
}
