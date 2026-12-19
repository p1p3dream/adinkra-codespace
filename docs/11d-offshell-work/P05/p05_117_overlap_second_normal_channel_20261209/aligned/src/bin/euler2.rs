use num_bigint::BigInt;
use num_rational::BigRational as Q;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{env, fs};
fn main() {
    let f = env::args().nth(1).unwrap();
    let raw = fs::read(f).unwrap();
    let sha = format!("{:x}", Sha256::digest(&raw));
    assert_eq!(
        sha,
        "f307ece52ccafaeb3688fa7e2280132e31bf8dda8e751e57be81b09fbbbb1767"
    );
    let v: Value = serde_json::from_slice(&raw).unwrap();
    let q = |x: &str| {
        if let Some((a, b)) = x.split_once('/') {
            Q::new(a.parse().unwrap(), b.parse().unwrap())
        } else {
            Q::from_integer(x.parse::<BigInt>().unwrap())
        }
    };
    let mut total = Q::from_integer(0.into());
    for row in v["proof"].as_array().unwrap() {
        let m = row["mask"].as_u64().unwrap();
        let e = 28 - i64::from(m.count_ones());
        let c = Q::new((e * (e + 2) + 4).into(), 2.into());
        total += q(row["product"].as_str().unwrap()) * c;
    }
    println!(
        "{}",
        json!({"schema":"p05-second-l44-euler","source_sha":sha,"scope":"only k=0,d=u=0,n=2; no new seed read","sum":total.to_string()})
    );
}
