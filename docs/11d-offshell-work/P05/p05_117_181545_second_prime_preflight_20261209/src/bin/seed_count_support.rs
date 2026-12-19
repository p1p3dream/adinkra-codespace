use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, process::Command};
fn h(x: &[u8]) -> String {
    format!("{:x}", Sha256::digest(x))
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 2);
    assert_eq!(
        h(&std::fs::read(&a[1]).unwrap()),
        "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796"
    );
    let raw = Command::new("gzip").args(["-dc", &a[1]]).output().unwrap();
    assert!(raw.status.success());
    assert_eq!(
        h(&raw.stdout),
        "0d3db12546724edc1dcabfac85ff2906efd7cba0acd5170b3d9be80cfe5bc2d8"
    );
    let doc: Value = serde_json::from_slice(&raw.stdout).unwrap();
    let mut dcount = BTreeMap::<i64, usize>::new();
    let mut joint = BTreeMap::<(i64, i64), usize>::new();
    let mut min = 16;
    let mut max = 0;
    for e in doc["entries"].as_array().unwrap() {
        let o = e[0].as_i64().unwrap();
        let r = e[1].as_i64().unwrap();
        let ix = e[3].as_array().unwrap();
        let n = ix.len() as i64;
        let d = r + 16 - n;
        assert_eq!(d, 5 + 2 * o);
        assert!(d >= 5);
        assert_eq!((e[2].as_u64().unwrap().count_ones() + n as u32) % 2, 0);
        assert!(n >= 5 - r && n <= 11 + r);
        *dcount.entry(d).or_default() += 1;
        *joint.entry((r, n)).or_default() += 1;
        min = min.min(n);
        max = max.max(n);
    }
    assert_eq!(dcount.values().sum::<usize>(), 216712);
    println!(
        "{}",
        json!({"d":dcount,"r_theta_mask_pop":joint.into_iter().map(|((r,n),c)|[r,n,c as i64]).collect::<Vec<_>>(),"min_pop":min,"max_pop":max,"value_contractions":0})
    );
}
