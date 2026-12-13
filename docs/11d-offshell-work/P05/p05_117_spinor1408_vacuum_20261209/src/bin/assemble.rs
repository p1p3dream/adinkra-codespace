use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, env, fs};
const P: i64 = 65521;
fn m(a: i64) -> i64 {
    a.rem_euclid(P)
}
fn pow(mut a: i64, mut n: i64) -> i64 {
    let mut z = 1;
    while n > 0 {
        if n % 2 == 1 {
            z = m(z * a)
        }
        a = m(a * a);
        n /= 2
    }
    z
}
fn rank(x: &[Vec<i64>]) -> (Vec<usize>, Vec<usize>) {
    let mut pivs = vec![];
    let mut cs = vec![];
    let mut b: Vec<Vec<i64>> = vec![];
    for (i, v) in x.iter().enumerate() {
        let mut w = v.clone();
        for (q, &j) in b.iter().zip(&cs) {
            let c: i64 = w[j];
            for (k, &s) in q.iter().enumerate() {
                w[k] = m(w[k] - c * s)
            }
        }
        if let Some(j) = w.iter().position(|&x| x != 0) {
            let iv = pow(w[j], P - 2);
            for v in &mut w {
                *v = m(*v * iv)
            }
            b.push(w);
            pivs.push(i);
            cs.push(j);
        }
    }
    (pivs, cs)
}
// Row determinant by Leibniz subset recurrence, no inverses or pivot searches.
fn det(a: &[Vec<i64>]) -> i64 {
    let n = a.len();
    assert!(n <= 20);
    assert!(a.iter().all(|v| v.len() == n));
    let mut d = vec![0; 1 << n];
    d[0] = 1;
    for mask in 1usize..1 << n {
        let row = mask.count_ones() as usize - 1;
        let mut x = 0;
        for j in 0..n {
            if mask & (1 << j) != 0 {
                let sign = 1 - 2 * ((mask >> (j + 1)).count_ones() as i64 % 2);
                x += sign * a[row][j] * d[mask ^ (1 << j)]
            }
        }
        d[mask] = m(x);
    }
    d[(1 << n) - 1]
}
fn minor(x: &[Vec<i64>], r: &[usize], c: &[usize]) -> Vec<Vec<i64>> {
    r.iter()
        .map(|&i| c.iter().map(|&j| x[i][j]).collect())
        .collect()
}
// Newton identities, division only by 1..n: independent of Gaussian pivots, valid since p>40.
fn newton(a: &[Vec<i64>]) -> i64 {
    let n = a.len();
    assert!(n <= 40);
    let mut v = a.to_vec();
    let mut tr = vec![];
    let mut e = vec![1];
    for k in 1..=n {
        tr.push(m((0..n).map(|i| v[i][i]).sum()));
        let b = m((1..=k)
            .map(|i| (if i % 2 == 0 { -1 } else { 1 }) * e[k - i] * tr[i - 1])
            .sum());
        e.push(m(b * pow(k as i64, P - 2)));
        if k != n {
            v = (0..n)
                .map(|i| {
                    (0..n)
                        .map(|j| m((0..n).map(|h| v[i][h] * a[h][j]).sum()))
                        .collect()
                })
                .collect();
        }
    }
    e[n]
}
fn main() {
    use std::collections::BTreeMap;
    let a = env::args().skip(1).collect::<Vec<_>>();
    assert!(
        a.len() >= 4 && a.len() % 4 == 0,
        "assemble GROUP AUDIT AUDIT_SHA SOURCE_MANIFEST quadruples"
    );
    let mut names = vec!["vac:straight".to_string(), "vac:center".to_string()];
    let mut table = BTreeMap::new();
    let mut coords = vec![];
    let mut parents = vec![];
    let mut seen = BTreeSet::new();
    for s in a.chunks_exact(4) {
        let b = fs::read(&s[1]).unwrap();
        let h = format!("{:x}", Sha256::digest(&b));
        assert_eq!(h, s[2]);
        assert!(seen.insert(h.clone()));
        let r: Value = serde_json::from_slice(&b).unwrap();
        assert_eq!(
            r["seed"],
            "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796"
        );
        assert_eq!(r["prime"], P);
        let sb = fs::read(&s[3]).unwrap();
        assert_eq!(
            r["source_manifest_sha"],
            format!("{:x}", Sha256::digest(&sb))
        );
        let sm: Value = serde_json::from_slice(&sb).unwrap();
        let key = sm["transport_sha"].as_str().unwrap();
        assert_eq!(sm["seed_reads"], 0);
        let add = r["appended_columns"]
            .as_array()
            .unwrap()
            .iter()
            .map(|id| format!("{}:{}:{}", s[0], key, id.as_str().unwrap()))
            .collect::<Vec<_>>();
        for n in &add {
            if !names.contains(n) {
                names.push(n.clone())
            }
        }
        let x: Vec<Vec<i64>> = serde_json::from_value(r["matrix"].clone()).unwrap();
        let cr: Vec<Vec<u8>> = serde_json::from_value(r["source_rows"].clone()).unwrap();
        assert_eq!(cr.len(), x.len());
        let rp: Vec<_> = serde_json::from_value(r["selected_rows"].clone()).unwrap();
        let cp: Vec<_> = serde_json::from_value(r["selected_columns"].clone()).unwrap();
        let d = newton(&minor(&x, &rp, &cp));
        assert_eq!(r["determinant"], d);
        assert_ne!(d, 0);
        for (site, v) in cr.into_iter().zip(x) {
            assert_eq!(v.len(), 2 + add.len());
            if !coords.contains(&site) {
                coords.push(site.clone());
            }
            let row = table.entry(site).or_insert_with(BTreeMap::new);
            for (n, y) in names[..2].iter().chain(add.iter()).zip(v) {
                assert!((0..P).contains(&y));
                if let Some(z) = row.insert(n.clone(), y) {
                    assert_eq!(z, y);
                }
            }
        }
        parents.push(h);
    }
    let mut points = vec![];
    let mut x = vec![];
    let mut gaps = vec![];
    for c in &coords {
        let r = &table[c];
        let missing = names.len() - r.len();
        if missing != 0 {
            gaps.push(json!({"site":c,"missing":missing}));
            continue;
        }
        points.push(c.clone());
        x.push(names.iter().map(|n| r[n]).collect::<Vec<_>>());
    }
    assert!(!x.is_empty());
    let (rs, cs) = rank(&x);
    let sub = minor(&x, &rs, &cs);
    let v = newton(&sub);
    assert_ne!(v, 0);
    if rs.len() <= 18 {
        assert_eq!(v, det(&sub));
    }
    println!(
        "{}",
        json!({"parents":parents,"prime":P,"columns":names,"common_sites":points,"incomplete":gaps,"selected_rows":rs,"selected_columns":cs,"minor":sub,"determinant":v,"rank_lower_bound":rs.len(),"regular_dimension_upper_bound_if_all_sources_qualified":40-rs.len(),"scope":"arithmetic on common qualified coordinates, missing entries excluded; physical promotion also requires source geometry identification"})
    );
}
