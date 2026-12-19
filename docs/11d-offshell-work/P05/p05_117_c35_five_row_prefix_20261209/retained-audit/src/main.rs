use serde_json::{json, Value};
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
// A row is an unknown functional on column space. Reconstruct its entire
// compatible affine family, not just the update's particular combination.
fn test(mut obs: Vec<[i64; N + 1]>, w: &[i64], raw: i64) -> usize {
    let mut lead = vec![];
    for k in 0..N {
        let r = lead.len();
        let Some(j) = (r..obs.len()).find(|&j| md(obs[j][k]) != 0) else {
            continue;
        };
        obs.swap(r, j);
        let b = inv(obs[r][k]);
        for x in &mut obs[r] {
            *x = md(*x * b)
        }
        let pivot = obs[r];
        for (i, row) in obs.iter_mut().enumerate() {
            if i != r {
                let a = row[k];
                for (x, y) in row.iter_mut().zip(pivot) {
                    *x = md(*x - a * y)
                }
            }
        }
        lead.push(k);
    }
    for row in &obs[lead.len()..] {
        assert!(
            row.iter().all(|x| *x == 0),
            "inconsistent physical observations"
        )
    }
    let mut annihilator = eq(w.to_vec(), -raw);
    for (j, &k) in lead.iter().enumerate() {
        let b = annihilator[k];
        for (x, y) in annihilator.iter_mut().zip(obs[j]) {
            *x = md(*x - b * y)
        }
    }
    assert!(
        annihilator.iter().all(|x| md(*x) == 0),
        "the normalized column does not vanish for every compatible completion"
    );
    N - lead.len()
}
fn main() {
    let args = env::args().collect::<Vec<_>>();
    assert_eq!(
        args.len(),
        3,
        "ticket path and authenticated SHA-256 required"
    );
    let pre = record(
        "../prefix.json",
        "1431a1f86cef9c2c3b832079ed7c41782b8b620cf982b9bd9535c6688369eb8a",
    );
    let binding = record(
        "assembly-thirteen-binding.json",
        pre["old_matrix_binding"].as_str().unwrap(),
    );
    let c = record(
        "common-thirteen.json",
        "79388ceece1d5d5ccec7ece60d535751664d7433a72f1f01441dd39fab5b8f0e",
    );
    let l = record(
        "L13.json",
        "330bad169404c765ac76400f9b7d16a9e678d40d09bb3b7d6465403f663f1bcc",
    );
    assert_eq!(l["x13"], c["vector"]);
    let mut piv: Vec<_> = binding["pivots"]
        .as_array()
        .unwrap()
        .iter()
        .map(vec)
        .collect();
    piv.push(vec(&c["vector"]));
    let mut diag = vec(&binding["pivot_diags"]);
    diag.push(n(&l["selected_scalar"]));
    assert_eq!(
        diag.iter().fold(n(&pre["prior_minor"]), |z, x| md(z * x)),
        61590
    );
    let tick = record(&args[1], &args[2]);
    assert_eq!(tick["p"], P);
    assert_eq!(tick["new_column_coefficient"], 1);
    let w = vec(&tick["prefix_coefficients"]);
    assert_eq!(w.len(), N);
    let mut raw = vec(&pre["raw"]);
    for p in tick["additional_raw"].as_array().unwrap() {
        assert_eq!(n(&p[0]) as usize, raw.len());
        raw.push(n(&p[1]));
    }
    let count = n(&tick["rows_cancelled"]) as usize;
    assert!((4..=N).contains(&count));
    let mut free = vec![];
    for i in 0..count {
        let mut obs = vec![];
        // The archived normalized pivot j vanishes on each earlier tested row.
        for j in 4..N {
            if i <= j {
                obs.push(eq(piv[j - 4].clone(), if i == j { diag[j - 4] } else { 0 }))
            }
        }
        if i < 4 {
            for (j, x) in vec(&pre["first_four_matrix"][i]).iter().enumerate() {
                let mut u = vec![0; N];
                u[j] = 1;
                obs.push(eq(u, *x));
            }
        } else {
            let step = &tick["steps"][i - 4];
            assert_eq!(n(&step["site"]) as usize, i);
            assert_eq!(n(&step["raw"]), raw[i]);
            for row in step["observation_certificate"].as_array().unwrap() {
                // Discard the emitted elimination multipliers. Only use bound observations.
                let item = &row[1];
                obs.push(eq(vec(&item[1]), n(&item[2])));
            }
        }
        free.push(test(obs, &w, raw[i]));
    }
    println!(
        "{}",
        json!({"verified_zero_rows":count,"compatible_row_freedoms":free,"normalized_column":w,"new_column_coefficient":1,"known_rank_lower_bound":13,"independent_site_evaluated":false})
    );
}
