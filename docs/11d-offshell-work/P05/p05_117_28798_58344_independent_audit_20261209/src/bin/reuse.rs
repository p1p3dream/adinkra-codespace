use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, env, fs, path::Path};
fn h(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn idx(p: &Path, j: usize) -> (BTreeMap<String, Value>, String) {
    let b = fs::read(p.join(format!("j{j}-index.jsonl"))).unwrap();
    (
        std::str::from_utf8(&b)
            .unwrap()
            .lines()
            .map(|l| {
                let v: Value = serde_json::from_str(l).unwrap();
                (v["file"].as_str().unwrap().to_string(), v)
            })
            .collect(),
        h(&b),
    )
}
fn strip(a: &[u8]) -> Value {
    let mut v: Value = serde_json::from_slice(a).unwrap();
    let o = v.as_object_mut().unwrap();
    for k in [
        "schema",
        "character_sha",
        "reuse_parent_sha",
        "reuse_parent_character_sha",
    ] {
        o.remove(k);
    }
    v
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 5, "NEW28798 OLD7150 NEW58344 OLD15400");
    let mut cases = vec![];
    for (rep, ni, oi, want) in [
        ("28798", 1, 2, [2, 8, 16, 22]),
        ("58344", 3, 4, [4, 16, 30, 38]),
    ] {
        let new = Path::new(&a[ni]);
        let old = Path::new(&a[oi]);
        for (i, j) in [1, 3, 5, 7].into_iter().enumerate() {
            let (x, hx) = idx(new, j);
            let (y, hy) = idx(old, j);
            let (mut im, mut ne, mut roots) = (0, 0, 0);
            for (k, v) in x {
                let b = fs::read(new.join(&k)).unwrap();
                assert_eq!(v["sha"], h(&b));
                let n = v["maps"].as_u64().unwrap() as usize;
                let z: Value = serde_json::from_slice(&b).unwrap();
                assert_eq!(z["expected_nullity"], n);
                assert_eq!(
                    z["rank"].as_u64().unwrap() + n as u64,
                    z["columns"].as_u64().unwrap()
                );
                assert_eq!(z["pivot_order_minor_det"], v["det"]);
                if let Some(o) = y.get(&k) {
                    let before = fs::read(old.join(&k)).unwrap();
                    assert_eq!(o["sha"], h(&before));
                    if b != before {
                        assert_eq!(v["reused_sha"], o["sha"]);
                        assert_eq!(z["reuse_parent_sha"], o["sha"]);
                        assert_eq!(strip(&b), strip(&before));
                    }
                    im += n;
                    roots += 1;
                } else {
                    ne += n;
                }
            }
            assert_eq!(im + ne, want[i]);
            cases.push(json!({"representation":rep,"j":j,"index_sha":hx,"parent_index_sha":hy,"equivalent_abstract_leaves":roots,"inherited_maps":im,"new_maps":ne}));
        }
    }
    println!(
        "{}",
        json!({"schema":"p05-higher-odd-towers-abstract-reuse-equality-v1","cases":cases,"physical_reads":0,"scope":"ordinary equal and re-proven provenance variants, identical highest equations and basis bytes after declared metadata; marked atlases and physical values not inherited"})
    );
}
