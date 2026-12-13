use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, env, fs, path::Path};
fn h(v: &[u8]) -> String {
    format!("{:x}", Sha256::digest(v))
}
fn idx(p: &Path, j: usize) -> BTreeMap<String, Value> {
    let b = fs::read_to_string(p.join(format!("j{j}-index.jsonl"))).unwrap();
    b.lines()
        .map(|x| {
            let v: Value = serde_json::from_str(x).unwrap();
            (v["file"].as_str().unwrap().to_string(), v)
        })
        .collect()
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3, "UNPACKED_NEW UNPACKED_OLD");
    let mut counts = vec![];
    for (j, q, r) in [(0, 2, 0), (2, 14, 0), (4, 27, 7), (6, 33, 17), (8, 17, 11)] {
        let new = Path::new(&a[1]).join(format!("j{j}"));
        let old = Path::new(&a[2]).join(format!("j{j}"));
        let v = idx(&new, j);
        let oldi = idx(&old, j);
        let (mut inh, mut fresh, mut leaves) = (0, 0, 0);
        for (n, z) in v {
            let b = fs::read(new.join(&n)).unwrap();
            assert_eq!(z["sha"], h(&b));
            let map: Value = serde_json::from_slice(&b).unwrap();
            assert_eq!(map["degree"], j);
            assert_eq!(map["prime"], 65521);
            assert_eq!(map["pivot_order_minor_det"], z["det"]);
            let maps = z["maps"].as_u64().unwrap();
            assert_eq!(map["expected_nullity"], maps);
            assert_eq!(
                map["rank"].as_u64().unwrap() + maps,
                map["columns"].as_u64().unwrap()
            );
            if let Some(p) = oldi.get(&n) {
                let a = fs::read(old.join(&n)).unwrap();
                assert_eq!(p["sha"], h(&a));
                assert_eq!(a, b);
                inh += maps;
                leaves += 1;
            } else {
                fresh += maps;
            }
        }
        assert_eq!((inh, fresh), (q, r));
        counts.push(json!([j, inh, fresh, leaves]));
    }
    println!(
        "{}",
        json!({"schema":"p05-45760-neutral-abstract-chart-reuse-v1","counts_j_inherited_fresh_equal_leaves":counts,"scope":"exact equality of inherited highest leaves only; no marked words, source transport or physical values reused","physical_reads":0})
    );
}
