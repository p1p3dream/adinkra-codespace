use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
};
const P: i64 = 65521;
fn m(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn inv(mut x: i64) -> i64 {
    assert!(x != 0);
    let (mut y, mut e) = (1, P - 2);
    while e > 0 {
        if e % 2 == 1 {
            y = m(y * x)
        }
        x = m(x * x);
        e /= 2;
    }
    y
}
fn ids(k: u32) -> [usize; 4] {
    std::array::from_fn(|i| ((k >> (5 * (3 - i))) & 31) as usize)
}
fn sector(k: u32) -> (usize, [i64; 4]) {
    let a = ids(k);
    (
        a.iter().filter(|&&i| i < 16).count(),
        std::array::from_fn(|d| {
            a.iter()
                .map(|i| 1 - 2 * (((i >> (3 - d)) & 1) as i64))
                .sum()
        }),
    )
}
fn sha(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn det(mut v: Vec<Vec<i64>>) -> i64 {
    let n = v.len();
    let mut d = 1;
    for i in 0..n {
        let j = (i..n).find(|&j| v[j][i] != 0).unwrap();
        if j != i {
            v.swap(i, j);
            d = m(-d)
        }
        let a = v[i][i];
        d = m(d * a);
        let q = inv(a);
        for j in i + 1..n {
            let z = m(v[j][i] * q);
            if z != 0 {
                for k in i..n {
                    v[j][k] = m(v[j][k] - z * v[i][k]);
                }
            }
        }
    }
    d
}
#[derive(Default)]
struct Block {
    ks: Vec<u32>,
    basis: BTreeMap<usize, Vec<i64>>,
    rows: Vec<Vec<i64>>,
    which: Vec<usize>,
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 4);
    let red = fs::read_to_string(&a[1]).unwrap();
    let ch = fs::read(&a[2]).unwrap();
    assert_eq!(
        sha(red.as_bytes()),
        "d80753088b94613460bcc2b5e04856146228a8165560a6b7e829e7dac1046f0e"
    );
    assert_eq!(
        sha(&ch),
        "0e22c5ec8c19aa39dfcb343c57ef2fc402de867a63d7c67af54ee7c66502646c"
    );
    let cv: Value = serde_json::from_slice(&ch).unwrap();
    let mut pv = BTreeSet::new();
    for l in red.lines().skip(1) {
        let (x, y) = l.split_once('\t').unwrap();
        let j = x.parse::<u32>().unwrap();
        pv.insert(j);
        for q in y.split_whitespace() {
            let k = q.split_once(':').unwrap().0.parse().unwrap();
            assert_eq!(sector(j), sector(k));
        }
    }
    let mut b: BTreeMap<(usize, i64), Block> = BTreeMap::new();
    for a in 0..32 {
        for c in a..32 {
            for d in c..32 {
                for e in d..32 {
                    let k = ((a * 32 + c) * 32 + d) * 32 + e;
                    if pv.contains(&k) {
                        continue;
                    }
                    let (r, w) = sector(k);
                    if w[0] == 2 * (r as i64) - 4 && w[1] == w[2] && w[1] == w[3] && w[1].abs() < 4
                    {
                        b.entry((r, (4 + w[1]) / 2)).or_default().ks.push(k);
                    }
                }
            }
        }
    }
    assert_eq!(b.len(), 15);
    let mut words = vec![];
    let mut rnd = 14765923821u64;
    let mut nxt = || {
        rnd ^= rnd << 13;
        rnd ^= rnd >> 7;
        rnd ^= rnd << 17;
        rnd
    };
    let cols = cv["columns"].as_array().unwrap();
    let ops: Vec<_> = cols.iter().filter(|o| o["kind"] == "unipotent").collect();
    assert_eq!(ops.len(), 20);
    for i in 0..2500 {
        if b.values().all(|s| s.rows.len() == s.ks.len()) {
            break;
        }
        let mut p = [0i64; 32];
        for i in [0, 7, 24, 31] {
            p[i] = 1
        }
        let mut word = vec![];
        if i > 0 {
            for _ in 0..36 {
                let j = (nxt() % 20) as usize;
                let c = if nxt() % 2 == 0 { -2 } else { 1 };
                word.push([j as i64, c]);
                let old = p;
                for t in ops[j]["spin16"].as_array().unwrap() {
                    let a = t[0].as_u64().unwrap() as usize;
                    let x = t[1].as_u64().unwrap() as usize;
                    let h = t[2].as_i64().unwrap();
                    for l in [0, 16] {
                        p[a + l] = m(p[a + l] + c * h * old[x + l]);
                    }
                }
            }
        }
        words.push(word);
        for g in b.values_mut() {
            if g.rows.len() == g.ks.len() {
                continue;
            }
            let row: Vec<_> =
                g.ks.iter()
                    .map(|&k| ids(k).iter().fold(1, |a, &i| m(a * p[i])))
                    .collect();
            let mut r = row.clone();
            for (&j, v) in &g.basis {
                let c = r[j];
                if c != 0 {
                    for k in j..r.len() {
                        r[k] = m(r[k] - c * v[k]);
                    }
                }
            }
            if let Some(j) = r.iter().position(|&x| x != 0) {
                let q = inv(r[j]);
                for v in &mut r {
                    *v = m(*v * q)
                }
                g.basis.insert(j, r);
                g.rows.push(row);
                g.which.push(i);
            }
        }
    }
    let mut out = vec![];
    for ((r, s), v) in b {
        assert_eq!(v.ks.len(), v.rows.len(), "incomplete at {r} {s}");
        let d = det(v.rows);
        assert_ne!(d, 0);
        out.push(json!({"r":r,"s":s,"columns":v.ks,"independent_word_indices":v.which,"det_mod_65521":d}));
    }
    let data = json!({"root_chart_hash":sha(&ch),"normal_form_hash":sha(red.as_bytes()),"words_in_native_application_order":words,"root_numbering":"unipotent subsequence of interpolation-chart.json columns in file order; pair = root index, signed parameter","sectors":out,"scope":"unisolvent for ALL 15 compact-Cartan and bidegree sectors of nonzero four-label archive entries; necessary RHS transports not computed here, no physical reads; no claim about other weights"});
    fs::write(&a[3], data.to_string()).unwrap();
}
