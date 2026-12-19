use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    env, fs,
    io::{self, BufRead},
};
fn main() {
    let a: Vec<_> = env::args().collect();
    let seal: Value = serde_json::from_slice(&fs::read(&a[1]).unwrap()).unwrap();
    assert_eq!(seal["binding"]["site"], json!([1, 180, 30, 49023]));
    assert_eq!(seal["binding"]["factor"], 64936);
    assert_eq!(seal["fixture_only"], false);
    assert_eq!(seal["visits"], 0);
    let mut h = Sha256::new();
    let mut v = vec![];
    for line in io::stdin().lock().lines() {
        let l = line.unwrap();
        let (k, w) = l.split_once('|').unwrap();
        let k: u32 = k.parse().unwrap();
        let w: u32 = w.parse().unwrap();
        assert!(
            k >> 28 <= 4 && (1..65521).contains(&w) && v.last().is_none_or(|&(last, _)| k > last)
        );
        h.update((k as u64).to_le_bytes());
        h.update(w.to_le_bytes());
        v.push((k, w));
    }
    let logical = format!("{:x}", h.finalize());
    assert_eq!(seal["stencil_logical"], logical);
    assert_eq!(seal["keys"], v.len());
    let data = serde_json::to_vec(&v).unwrap();
    let sha = format!("{:x}", Sha256::digest(&data));
    fs::write(&a[2], data).unwrap();
    println!(
        "{}",
        json!({"logical":logical,"json_sha":sha,"keys":v.len(),"site":seal["binding"]["site"],"scale_already_applied":64936,"native_visits":0})
    );
}
