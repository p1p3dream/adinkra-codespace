use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, env, fs, path::Path};
const P: i64 = 65521;
type V = Vec<(u32, u32)>;
fn sha(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn read(p: &Path, pin: &str) -> Vec<u8> {
    let b = fs::read(p).unwrap();
    assert_eq!(sha(&b), pin);
    b
}
fn sorted(p: &Path, h: &str) -> V {
    let a: V = serde_json::from_slice(&read(p, h)).unwrap();
    assert!(a.windows(2).all(|x| x[0].0 < x[1].0));
    assert!(
        a.iter()
            .all(|&(k, v)| k >> 28 <= 4 && (1..65521).contains(&v))
    );
    a
}
fn chart(dir: &Path, receipt: &Path, tuple: Value) -> V {
    let r = fs::read(receipt).unwrap();
    assert_eq!(r, fs::read(dir.join("receipt.json")).unwrap());
    let r: Value = serde_json::from_slice(&r).unwrap();
    assert_eq!(r["tuple"], tuple);
    assert_eq!(r["additional_scale"], 1);
    let plan: Vec<Value> = serde_json::from_slice(&read(
        &dir.join("plan.json"),
        r["plan_sha"].as_str().unwrap(),
    ))
    .unwrap();
    let mut a = vec![];
    for (i, row) in plan.iter().enumerate() {
        assert_eq!(row["index"], i);
        let b = read(
            &dir.join(format!("passes/{i:05}.bin")),
            row["sha"].as_str().unwrap(),
        );
        assert_eq!(row["rows"].as_u64().unwrap() * 8, b.len() as u64);
        for v in b.chunks_exact(8) {
            a.push((
                u32::from_le_bytes(v[..4].try_into().unwrap()),
                u32::from_le_bytes(v[4..].try_into().unwrap()),
            ));
        }
    }
    assert_eq!(r["rows"], a.len());
    a.sort_unstable();
    assert!(a.windows(2).all(|x| x[0].0 < x[1].0));
    a
}
fn merge(a: &V, c: i64, b: &V, d: i64) -> V {
    let mut m: BTreeMap<u32, i64> = BTreeMap::new();
    for (arr, w) in [(a, c), (b, d)] {
        for &(k, y) in arr {
            *m.entry(k).or_default() += w * y as i64;
        }
    }
    m.into_iter()
        .filter_map(|(k, y)| {
            let v = y.rem_euclid(P) as u32;
            (v != 0).then_some((k, v))
        })
        .collect()
}
fn describe(a: &V) -> Value {
    json!({"keys":a.len(),"sha":sha(&serde_json::to_vec(a).unwrap())})
}
fn main() {
    let v: Vec<_> = env::args().collect();
    let e = Path::new(&v[1]);
    let dir = Path::new(&v[2]);
    let base = Path::new(&v[3]);
    let s = chart(
        &dir.join("s/stencil"),
        &e.join("v1-s-stencil.json"),
        json!([1, 120, 30, 32703]),
    );
    let t = chart(
        &dir.join("t/stencil"),
        &e.join("v1-t-stencil.json"),
        json!([1, 180, 30, 49023]),
    );
    let ws = sorted(
        Path::new(&v[4]),
        "459b01c4aa0fbf993087d9f2cdfcf0826e86309892864584be9c2dbe289e2932",
    );
    let wh = sorted(
        &base.join("h-additive-old-stencil.json"),
        "a074e70620c0eacad7e5d2dd7a365dd5b0a96358d51998244159fc0af3399203",
    );
    let wg = sorted(
        &base.join("g-positive-lower-stencil.json"),
        "988d229c87551ad915d3847d526ee9711e5db33e847b5722767eda52d3c96b5e",
    );
    let raw = sorted(
        Path::new(&v[5]),
        "fb1b005b96ec76f4bb87518f60ebef2a3de3446725024c01e5c2ec8b18898bbc",
    );
    let gs = merge(&s, 1, &ws, -1);
    let gt = merge(&t, 1, &wg, -1);
    let ht = merge(&raw, 1, &wh, 1);
    let mut j = json!({"provenance":"termwise recomposition of both original columns at two held-out sites; no native reads","gs":describe(&gs),"gt":describe(&gt),"ht":describe(&ht)});
    if v.len() > 6 {
        let ht: i64 = v[6].parse().unwrap();
        assert!((0..P).contains(&ht));
        j["ht_audited_value"] = json!(ht);
        j["D"] = describe(&merge(&gt, 841, &gs, -ht));
    }
    println!("{}", serde_json::to_string_pretty(&j).unwrap());
}
