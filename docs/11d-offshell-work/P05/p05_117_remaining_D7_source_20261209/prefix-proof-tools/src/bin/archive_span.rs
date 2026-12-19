// Test separately recorded whole-row observations on the pinned affine family.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs};
const P: i64 = 65521;
fn md(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn load(p: &str, s: &str) -> Value {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), s);
    serde_json::from_slice(&b).unwrap()
}
fn vv(v: &Value) -> Vec<i64> {
    serde_json::from_value(v.clone()).unwrap()
}
fn main() {
    let a = env::args().collect::<Vec<_>>();
    assert_eq!(a.len(), 3);
    let f = load(
        &a[1],
        "850e30aee3c4fae51a9bec4cb1c585691129d5b24e18ec7bf896208bb4229d6c",
    );
    let olds = load(
        &a[2],
        "4017d1ee78e0744e2b236fd8caf951b6f550ca6d771ef1061b38333fc5929a50",
    );
    let ws = f["monic_basis"]
        .as_array()
        .unwrap()
        .iter()
        .map(vv)
        .collect::<Vec<_>>();
    let row = &f["rows"][9];
    let part = vv(&row["monic_particular"]);
    let ker = vv(&row["monic_kernel"][0]);
    assert_eq!(row["freedoms"], 1);
    let express = |mut w: Vec<i64>| {
        let mut b = vec![0; 13];
        w.resize(13, 0);
        for j in (0..13).rev() {
            b[j] = w[j];
            for k in 0..13 {
                w[k] = md(w[k] - ws[j][k] * b[j]);
            }
        }
        assert!(w.iter().all(|x| *x == 0));
        b
    };
    let eval = |b: &[i64], w: &[i64]| md(b.iter().zip(w).map(|(x, y)| x * y).sum::<i64>());
    let mut report = vec![];
    for o in olds["whole"].as_array().unwrap() {
        let b = express(vv(&o["weight"]));
        let y = eval(&b, &part);
        let z = eval(&b, &ker);
        if z == 0 {
            assert_eq!(y, o["scalar"].as_i64().unwrap());
        }
        report.push(
            json!({"name":o["label"],"recorded":o["scalar"],"particular":y,"kernel_pairing":z}),
        );
    }
    let mut choices = vec![];
    for (k, o) in olds["splits"].as_object().unwrap() {
        let b = express(vv(&o["weight"]));
        choices.push(json!({"name":k,"kernel_pairing":eval(&b,&ker),"support":o["support"],"stencil_only":true,"sha":o["sha"]}));
    }
    let mut u = vec![];
    for j in 0..13 {
        let mut e = vec![0; 13];
        e[j] = 1;
        let b = express(e);
        u.push(json!({"old_unit":j,"kernel_pairing":eval(&b,&ker),"particular":eval(&b,&part)}));
    }
    println!("{}",serde_json::to_string_pretty(&json!({"whole":report,"signed_stencil_only":choices,"units":u,"field":P,"site_index":9})).unwrap());
}
