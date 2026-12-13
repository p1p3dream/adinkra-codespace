use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::BTreeMap,
    io::{self, Read},
};
fn main() {
    let mut b = vec![];
    io::stdin().read_to_end(&mut b).unwrap();
    let mut v = vec![];
    let mut i = 0;
    while i < b.len() {
        let c = b[i];
        if c == b'"' {
            v.push(c);
            i += 1;
            while i < b.len() {
                let c = b[i];
                v.push(c);
                i += 1;
                if c == b'\\' {
                    v.push(b[i]);
                    i += 1;
                } else if c == b'"' {
                    break;
                }
            }
        } else if c == b'-' || c.is_ascii_digit() {
            let j = i;
            if c == b'-' {
                i += 1;
            }
            assert!(b[i].is_ascii_digit());
            while i < b.len() && b[i].is_ascii_digit() {
                i += 1;
            }
            v.push(b'"');
            v.extend_from_slice(&b[j..i]);
            v.push(b'"');
        } else {
            v.push(c);
            i += 1;
        }
    }
    let doc: Value = serde_json::from_slice(&v).unwrap();
    let ord = &doc["coordinate_order"];
    assert_eq!(ord[5], "denominator");
    let entries = doc["entries"].as_array().unwrap();
    let mut ds = BTreeMap::new();
    for r in entries {
        assert_eq!(r.as_array().unwrap().len(), 6);
        let s = r[5].as_str().unwrap();
        assert!(!s.is_empty() && s.bytes().all(|c| c.is_ascii_digit()));
        let n = s
            .bytes()
            .fold(0u64, |a, c| (a * 10 + (c - b'0') as u64) % 65521);
        assert_ne!(n, 0);
        ds.insert(s, n);
    }
    assert!(!ds.is_empty());
    println!(
        "{}",
        json!({"scope":"all rational input seed denominators only; no physical contraction","exact_uncompressed_sha":format!("{:x}",Sha256::digest(&b)),"entries":entries.len(),"distinct_denominators":ds,"all_units_mod_65521":true})
    );
}
