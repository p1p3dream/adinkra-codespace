use num_rational::BigRational as Q;
use num_traits::{One, Zero};
use serde_json::{json, Value as V};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, fmt::Write as _, fs, path::Path, process::Command};
type K = (u32, u32, u32);
type M = BTreeMap<K, Q>;
fn h(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn i(v: &V) -> u32 {
    v.as_u64().unwrap().try_into().unwrap()
}
fn frac(v: &V) -> Q {
    v.as_str().unwrap().parse().unwrap()
}
fn key(a: &V) -> K {
    let mut m = 0;
    let mut last = None;
    for v in a[2].as_array().unwrap() {
        let j = i(v);
        assert!(j < 16 && last.is_none_or(|k| j > k));
        m |= 1 << j;
        last = Some(j)
    }
    let u = i(&a[1]);
    assert!(u < 256);
    (i(&a[0]), u, m)
}
fn entries(a: &V) -> M {
    let mut m = M::new();
    for v in a.as_array().unwrap() {
        let q = frac(&v[3]);
        assert!(!q.is_zero() && m.insert(key(v), q).is_none());
    }
    m
}
fn add(m: &mut M, k: K, v: Q) {
    *m.entry(k).or_default() += v;
    if m[&k].is_zero() {
        m.remove(&k);
    }
}
fn signs(n: u32) -> i32 {
    if n % 2 == 0 {
        1
    } else {
        -1
    }
}
fn d(a: &M, normal: bool) -> M {
    let mut b = M::new();
    for (&(r, u, m), v) in a {
        for j in [0, 7] {
            let k = if normal { 15 - j } else { j };
            let bit = 1 << k;
            if ((m & bit) != 0) == normal {
                let mut s = signs((m & (bit - 1)).count_ones() + u.count_ones());
                if normal {
                    s *= -signs((j & 5u32).count_ones());
                }
                add(
                    &mut b,
                    (r + 1, u, m ^ bit),
                    if s == 1 { v.clone() } else { -v },
                );
            }
        }
        if !normal {
            for k in [7, 0] {
                let bit = 1 << k;
                if u & bit == 0 {
                    add(
                        &mut b,
                        (r, u ^ bit, m),
                        if signs((u & (bit - 1)).count_ones()) == 1 {
                            v.clone()
                        } else {
                            -v
                        },
                    )
                }
            }
        }
    }
    b
}
fn sum(mut x: M, y: M) -> M {
    for (k, v) in y {
        add(&mut x, k, v)
    }
    x
}
fn at(x: &M, g: u32) -> M {
    x.iter()
        .filter(|((r, _, m), _)| r + 16 - m.count_ones() == g)
        .map(|(&k, v)| (k, v.clone()))
        .collect()
}
fn export(dir: &Path, n: &str, x: &M) -> V {
    let mut t = String::new();
    for ((r, u, m), q) in x {
        writeln!(t, "{r}\t{u}\t{m}\t{}\t{}", q.numer(), q.denom()).unwrap()
    }
    let path = format!("{n}.tsv");
    fs::write(dir.join(&path), &t).unwrap();
    json!({"file":path,"sha256":h(t.as_bytes()),"entries":x.len()})
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert!(args.len() == 4);
    let w = fs::read(&args[1]).unwrap();
    assert_eq!(
        h(&w),
        "e47174403620bf6c453b37daef66747f08c5c7daabf540b91a82d88754365a58"
    );
    let o = Command::new("gzip")
        .args(["-dc", &args[1]])
        .output()
        .unwrap();
    assert!(o.status.success());
    let doc: V = serde_json::from_slice(&o.stdout).unwrap();
    let c = fs::read(&args[2]).unwrap();
    assert_eq!(doc["wave"].as_str().unwrap(), h(&c));
    let chart: V = serde_json::from_slice(&c).unwrap();
    let z = &chart["chart"];
    let f = entries(&doc["field"]);
    let e = entries(&doc["equation"]);
    let f0 = at(&f, 3);
    let f1 = at(&f, 5);
    let e1 = at(&e, 5);
    assert_eq!(f0, entries(&chart["field_lift"]["sparse_evaluated_corner"]));
    let mut read = Q::zero();
    let rows = z["ambient_detector_rows"].as_array().unwrap();
    let coeff = z["ambient_detector_coefficients"].as_array().unwrap();
    assert_eq!(rows.len(), coeff.len());
    for (irow, q) in rows.iter().zip(coeff) {
        let k = key(&z["probe_coordinates"][i(irow) as usize]);
        if let Some(v) = f0.get(&k) {
            read += frac(q) * v
        }
    }
    assert_eq!(read, Q::one());
    assert!(d(&f0, false).is_empty());
    let n = d(&f0, true);
    let b = d(&f1, false);
    assert_eq!(sum(n.clone(), b.clone()), e1);
    assert_eq!(e1, entries(&doc["divided_normal_leading"]));
    assert!(d(&n, false).is_empty() && d(&e1, false).is_empty());
    assert_eq!(sum(d(&f, false), d(&f, true)), e);
    assert!(sum(d(&e, false), d(&e, true)).is_empty());
    let p = Path::new(&args[3]);
    let v = json!({"scope":"exact native calibration and representative comparison at the archived gravitational point; not candidate evaluations, not an equation-side detector","member_sha256":h(&w),"field_chart_sha256":h(&c),"normalized_field_read":read.to_string(),"field_terms":f.len(),"equation_terms":e.len(),"whole_chain_identities":true,"normal_cohomologous_mod_boundary":true,"output":[export(p,"field0",&f0),export(p,"field1",&f1),export(p,"normal-field0",&n),export(p,"d0-field1",&b),export(p,"first-equation",&e1)]});
    let s = serde_json::to_string_pretty(&v).unwrap() + "\n";
    fs::write(p.join("calibration.json"), &s).unwrap();
    println!("{s}");
}
