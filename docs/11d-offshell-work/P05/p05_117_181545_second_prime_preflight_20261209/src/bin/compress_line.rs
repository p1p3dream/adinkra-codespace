use serde_json::{Value, json};
use std::{
    collections::BTreeMap,
    fs,
    io::{BufRead, BufReader},
};
const P: i64 = 65537;
fn fold(m: u16) -> u8 {
    m as u8 ^ ((m >> 8) as u8).reverse_bits()
}
fn pow(mut a: i64, mut e: i64) -> i64 {
    let mut z = 1;
    while e > 0 {
        if e & 1 != 0 {
            z = z * a % P;
        }
        a = a * a % P;
        e >>= 1;
    }
    z
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 4);
    let b = |p: &str| serde_json::from_slice::<Value>(&fs::read(p).unwrap()).unwrap();
    let k = b(&a[1]);
    let s = b(&a[2]);
    let c: Vec<String> = serde_json::from_value(s["columns"].clone()).unwrap();
    let v: Vec<i64> = serde_json::from_value(k["second_line"].clone()).unwrap();
    assert_eq!((v.len(), c.len()), (90, 90));
    let x: BTreeMap<_, _> = c.iter().zip(v).collect();
    let mut out = vec![];
    for j in [1, 3, 5, 7] {
        let mut w = BTreeMap::<(i8, u16, u8, i8), i64>::new();
        for l in BufReader::new(fs::File::open(format!("{}/j{j}/transport.tsv", a[3])).unwrap())
            .lines()
            .skip(1)
        {
            let l = l.unwrap();
            let f: Vec<_> = l.split('\t').collect();
            let key = (
                f[1].parse().unwrap(),
                f[2].parse().unwrap(),
                f[3].parse().unwrap(),
                f[4].parse().unwrap(),
            );
            let p = f[5].parse::<i64>().unwrap();
            let y = w.entry(key).or_default();
            *y = (*y + x[&f[0].to_string()] * p).rem_euclid(P);
        }
        w.retain(|_, v| *v != 0);
        let mut all = true;
        let mut pairs = true;
        let mut plus = vec![];
        for (&(e, m, a, d), v) in &w {
            all &= d == -1 && a == 192 ^ fold(m);
            pairs &= w.get(&(-e, m, a, d)) == Some(v);
            if e == 1 {
                plus.push([i64::from(m), i64::from(a), *v]);
            }
        }
        let anchor = plus.first().unwrap()[2];
        let scale = pow(anchor, P - 2);
        let hist = plus.iter().fold(BTreeMap::<i64, usize>::new(), |mut m, r| {
            *m.entry(r[2] * scale % P).or_default() += 1;
            m
        });
        out.push(json!({"grade":j,"terms":w.len(),"all_dminus1_w192xor_fold":all,"paired_equal":pairs,"anchor":plus[0],"normalized_histogram":hist,"plus_entries_mask_w_value":plus}));
    }
    println!(
        "{}",
        json!({"prime":P,"grade_compressions":out,"physical_reads":0})
    );
}
