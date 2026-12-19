use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs};
const P: i64 = 65521;
const N: usize = 13;
fn md(a: i64) -> i64 {
    a.rem_euclid(P)
}
fn inv(a: i64) -> i64 {
    assert_ne!(md(a), 0);
    let (mut t, mut b, mut e) = (1, md(a), P - 2);
    while e > 0 {
        if e % 2 == 1 {
            t = md(t * b);
        }
        b = md(b * b);
        e /= 2;
    }
    t
}
fn record(p: &str, expected: &str) -> Value {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), expected);
    serde_json::from_slice(&b).unwrap()
}
fn n(v: &Value) -> i64 {
    v.as_i64().unwrap()
}
fn vec(v: &Value) -> Vec<i64> {
    v.as_array().unwrap().iter().map(n).collect()
}
fn eq(v: Vec<i64>, rhs: i64) -> [i64; N + 1] {
    assert!(v.len() <= N);
    let mut a = [0; N + 1];
    a[..v.len()].copy_from_slice(&v);
    a[N] = rhs;
    a
}
fn dot(v: &[i64], w: &[i64]) -> i64 {
    md(v.iter().zip(w).map(|(a, b)| a * b).sum())
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3);
    let base = &a[1];
    let files = format!("{base}/retained-audit");
    let pre = record(
        &format!("{base}/prefix.json"),
        "1431a1f86cef9c2c3b832079ed7c41782b8b620cf982b9bd9535c6688369eb8a",
    );
    let binding = record(
        &format!("{files}/assembly-thirteen-binding.json"),
        "dd7c43edbf61d32a7f497a70db9eb58155d2c421490a735a9478c1a45c1216e1",
    );
    let cc = record(
        &format!("{files}/common-thirteen.json"),
        "79388ceece1d5d5ccec7ece60d535751664d7433a72f1f01441dd39fab5b8f0e",
    );
    let l = record(
        &format!("{files}/L13.json"),
        "330bad169404c765ac76400f9b7d16a9e678d40d09bb3b7d6465403f663f1bcc",
    );
    let tick = record(
        &format!("{base}/thirteen-row-update.json"),
        "b579d22d0c988e40924a7f85bf20e5a5305606790186086a4f3f8889a50e3eb5",
    );
    let t = record(
        &a[2],
        "0b9444a71796ad9a9f6709fd49b50610582f5ea267baf248fd461860e78c2389",
    );
    let mut ws = t["monic_W0_to_W7"].as_array().unwrap()[..4]
        .iter()
        .map(vec)
        .collect::<Vec<_>>();
    for x in binding["pivots"].as_array().unwrap() {
        let mut w = vec(x);
        w.resize(N, 0);
        ws.push(w);
    }
    assert_eq!(l["x13"], cc["vector"]);
    ws.push(vec(&cc["vector"]));
    for (j, w) in ws.iter().enumerate() {
        assert_eq!(w.len(), N);
        assert_eq!(w[j], 1);
        assert!(w[j + 1..].iter().all(|x| *x == 0));
    }
    for j in 0..8 {
        assert_eq!(ws[j], vec(&t["monic_W0_to_W7"][j]));
    }
    let mut diags = vec(&binding["pivot_diags"]);
    diags.push(n(&l["selected_scalar"]));
    let mut out = vec![];
    let wf = vec(&tick["prefix_coefficients"]);
    for i in 0..N {
        let mut obs = vec![];
        for j in 4..N {
            if i <= j {
                obs.push(eq(ws[j].clone(), if i == j { diags[j - 4] } else { 0 }));
            }
        }
        let raw;
        if i < 4 {
            raw = n(&pre["raw"][i]);
            for (j, v) in vec(&pre["first_four_matrix"][i]).iter().enumerate() {
                let mut e = vec![0; N];
                e[j] = 1;
                obs.push(eq(e, *v));
            }
        } else {
            let step = &tick["steps"][i - 4];
            assert_eq!(n(&step["site"]) as usize, i);
            raw = n(&step["raw"]);
            for item in step["observation_certificate"].as_array().unwrap() {
                obs.push(eq(vec(&item[1][1]), n(&item[1][2])));
            }
        }
        let frozen = obs.clone();
        let mut piv = vec![];
        for k in 0..N {
            let pos = piv.len();
            if let Some(j) = (pos..obs.len()).find(|&j| md(obs[j][k]) != 0) {
                obs.swap(pos, j);
                let a = inv(obs[pos][k]);
                for x in &mut obs[pos] {
                    *x = md(*x * a);
                }
                let row = obs[pos];
                for (h, rr) in obs.iter_mut().enumerate() {
                    if h != pos {
                        let z = rr[k];
                        for (x, b) in rr.iter_mut().zip(row) {
                            *x = md(*x - z * b);
                        }
                    }
                }
                piv.push(k);
            }
        }
        assert!(obs[piv.len()..].iter().flatten().all(|&v| v == 0));
        let mut part = vec![0; N];
        let mut ker = vec![];
        for (r, &j) in piv.iter().enumerate() {
            part[j] = obs[r][N];
        }
        for j in 0..N {
            if !piv.contains(&j) {
                let mut v = vec![0; N];
                v[j] = 1;
                for (h, &k) in piv.iter().enumerate() {
                    v[k] = md(-obs[h][j]);
                }
                ker.push(v);
            }
        }
        for r in &frozen {
            assert_eq!(dot(&r[..N], &part), md(r[N]));
            for v in &ker {
                assert_eq!(dot(&r[..N], v), 0);
            }
        }
        assert_eq!(md(dot(&wf, &part) + raw), 0);
        assert!(ker.iter().all(|k| dot(&wf, k) == 0));
        let mp = ws.iter().map(|w| dot(w, &part)).collect::<Vec<_>>();
        let mk = ker
            .iter()
            .map(|k| ws.iter().map(|w| dot(w, k)).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        assert!(mp[i + 1..].iter().all(|&x| x == 0) && mp[i] != 0);
        assert!(mk.iter().all(|k| k[i..].iter().all(|&x| x == 0)));
        if i < 8 {
            assert_eq!(&mp[..8], &vec(&t["triangular_response_rows0_to7"][i]));
        }
        out.push(json!({"index":i,"monic_particular":mp,"monic_kernel":mk,"freedoms":ker.len(),"diagonal":mp[i],"inverse":inv(mp[i])}));
    }
    assert_eq!(
        out.iter().map(|v| n(&v["freedoms"])).collect::<Vec<_>>(),
        vec![0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 9, 10, 11]
    );
    println!("{}",serde_json::to_string_pretty(&json!({"field":P,"rows":out,"monic_basis":ws,"note":"A weighted lower read is archived if and only if its dot product with EVERY listed monic kernel vector is zero. The particular alone is not a measured missing read."})).unwrap());
}
