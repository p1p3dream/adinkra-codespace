use num_bigint::BigInt;
use num_rational::BigRational as Q;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, env, fs, process::Command};
type Key = (u8, u8, u16);
const SEED: &str = "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796";
const DET: &str = "526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b";
fn pinned(p: &str, d: &str) -> Vec<u8> {
    let x = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&x)), d);
    x
}
fn q(a: &str, b: &str) -> Q {
    Q::new(a.parse::<BigInt>().unwrap(), b.parse::<BigInt>().unwrap())
}
fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3);
    pinned(&args[1], SEED);
    let det: Value = serde_json::from_slice(&pinned(&args[2], DET)).unwrap();
    let mut row = BTreeMap::<Key, Q>::new();
    for t in det["literal_read"].as_array().unwrap() {
        let val = |i: usize| t[i].as_u64().unwrap();
        let k = (
            val(0).try_into().unwrap(),
            val(1).try_into().unwrap(),
            val(2).try_into().unwrap(),
        );
        assert!(row
            .insert(k, q(t[3].as_str().unwrap(), t[4].as_str().unwrap()))
            .is_none());
    }
    assert_eq!(row.len(), 44);
    assert!(row
        .keys()
        .all(|(r, _, m)| u32::from(*r) + 16 - m.count_ones() == 5));
    let raw = Command::new("gzip")
        .args(["-cd", &args[1]])
        .output()
        .unwrap();
    assert!(raw.status.success());
    let doc = std::str::from_utf8(&raw.stdout).unwrap();
    let (schema, entries) = doc.split_once("\"entries\":[[").unwrap();
    assert!(schema.contains("\"delta_power\",\"radical_lambda_degree\",\"active_right_mask\",\"radical_theta_word\",\"numerator\",\"denominator\""));
    let mut hit = BTreeMap::new();
    // Parse the coordinate keys only. Decode rational coefficients only for 44 requested keys.
    for part in entries.strip_suffix("]]}").unwrap().split("],[") {
        let (head, post) = part.split_once(",[").unwrap();
        let mut pre = head.split(',');
        let power: i8 = pre.next().unwrap().parse().unwrap();
        if power != 0 {
            continue;
        }
        let r: u8 = pre.next().unwrap().parse().unwrap();
        let u: u8 = pre.next().unwrap().parse().unwrap();
        let (w, value) = post.split_once("],").unwrap();
        let mut mask = 0u16;
        let mut prev = None;
        for k in w.split(',').filter(|x| !x.is_empty()) {
            let k: u32 = k.parse().unwrap();
            assert!(prev.is_none_or(|h| h < k) && k < 16);
            mask |= 1 << k;
            prev = Some(k);
        }
        let key = (r, u, mask);
        if !row.contains_key(&key) {
            continue;
        }
        assert_eq!(usize::from(r) + 16 - mask.count_ones() as usize, 5);
        let (a, b) = value.split_once(',').unwrap();
        assert!(hit.insert(key, q(a, b)).is_none());
    }
    assert_eq!(hit.len(), 44);
    let mut dot = Q::from_integer(0.into());
    let mut proof = Vec::new();
    for (k, d) in row {
        let x = &hit[&k];
        let p = &d * x;
        dot += &p;
        proof.push(json!({"r":k.0,"right":k.1,"mask":k.2,"w":x.to_string(),"weight":d.to_string(),"product":p.to_string()}));
    }
    assert_eq!(dot, Q::from_integer(1.into()));
    println!("{}",serde_json::to_string_pretty(&json!({"schema":"p05-normalization-marked-untransported-v1","seed_sha":SEED,"detector_sha":DET,"normal_parameter":"delta=-p^2/4","power":0,"radical_count":5,"opposite_orientation":"not applied; positive untransported seed marking","keys":44,"dot":dot.to_string(),"proof":proof})).unwrap());
}
