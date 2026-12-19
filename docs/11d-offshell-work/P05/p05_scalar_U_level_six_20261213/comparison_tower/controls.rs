// Small integer tests for the incoming comparison. No physical matrix is instantiated.
use std::collections::BTreeMap;
#[allow(dead_code)]
mod raw {
    include!("../../p05_117_transverse_restriction_20261212/regular/strict_parent/vertex.rs");
    pub fn table() -> Vec<Poly> {
        forms()
    }
}
type Row = BTreeMap<usize, i64>;
fn add(v: &mut Row, j: usize, c: i64) {
    let a = v.get(&j).unwrap_or(&0) + c;
    if a == 0 {
        v.remove(&j);
    } else {
        v.insert(j, a);
    }
}
fn gcd(mut x: i64, mut y: i64) -> i64 {
    while y != 0 {
        (x, y) = (y, x % y);
    }
    x.abs()
}
fn pivot(mut v: Row, rows: &mut BTreeMap<usize, Row>) {
    while let Some((&j, &a)) = v.first_key_value() {
        if let Some(u) = rows.get(&j) {
            let b = u[&j];
            for n in v.values_mut() {
                *n *= b;
            }
            for (&k, &c) in u {
                add(&mut v, k, -c * a);
            }
            let g = v.values().fold(0, |z, &n| gcd(z, n));
            if g > 1 {
                for n in v.values_mut() {
                    *n /= g;
                }
            }
        } else {
            rows.insert(j, v);
            return;
        }
    }
}
fn gamma(i: usize, s: usize) -> Option<(usize, i64)> {
    if i == 10 {
        return Some((s, (-1i64).pow(s.count_ones())));
    }
    let bit = 1 << (i % 5);
    if (s & bit == 0) != (i < 5) {
        return None;
    }
    Some((s ^ bit, (-1i64).pow((s & (bit - 1)).count_ones())))
}
fn spin() {
    let mut linear = BTreeMap::new();
    let mut eval = BTreeMap::new();
    for i in 0..11 {
        let mut w = Row::new();
        for s in 0..32 {
            if let Some((z, c)) = gamma(i, s) {
                pivot(Row::from([(z, c)]), &mut linear);
                if s == 0 || s == 31 {
                    add(&mut w, z, c);
                }
            }
        }
        if i == 10 {
            assert_eq!(eval.len(), 10);
        }
        pivot(w, &mut eval);
    }
    assert_eq!((linear.len(), eval.len()), (32, 11));
    let mut q = BTreeMap::new();
    for (a, f) in raw::table().iter().enumerate() {
        for (pair, &c) in f {
            let (s, t) = (pair[0], pair[1]);
            let m = if s == t { 1 } else { 2 };
            assert_eq!(c.abs(), m);
            assert!(q.insert((s, t), (a, c / m)).is_none());
        }
    }
    // Eliminate all uncontracted symmetric pairs before taking a rank.
    let mut first = BTreeMap::new();
    let mut constraints = BTreeMap::new();
    for s in 0..32 {
        for t in s..32 {
            let mut pairs = vec![(s, t, 1)];
            if let Some(&(a, c)) = q.get(&(s, t)) {
                if let Some(&(u, v, b)) = first.get(&a) {
                    pairs.push((u, v, -c * b));
                } else {
                    first.insert(a, (s, t, c));
                    continue;
                }
            }
            for i in 0..11 {
                let mut w = Row::new();
                for &(x, y, k) in &pairs {
                    for (z, h) in [(x, y), (y, x)] {
                        if let Some((u, c)) = gamma(i, z) {
                            add(&mut w, u * 32 + h, c * k);
                        }
                    }
                }
                pivot(w, &mut constraints);
            }
        }
    }
    assert_eq!((first.len(), constraints.len()), (11, 968));
    let remain = 1024 - constraints.len();
    assert_eq!(remain, 56);
    let g = 352 - linear.len() + remain - 55;
    assert_eq!(g, 321);
    println!(
        "gamma trace rank {}, vacuum+top evaluation {} (no parity 10)",
        linear.len(),
        eval.len()
    );
    println!(
        "11 x 517 relations: integral rank {}, quotient {}, extra relations {} + {} = {}",
        constraints.len(),
        remain,
        352 - linear.len(),
        remain - 55,
        g
    );
    let raw = 5632 + 11 + g;
    assert_eq!((raw, raw - 528 + 32 - 1), (5964, 5467));
    println!(
        "second incoming cover slots {}, regular rank {}",
        raw,
        raw - 528 + 32 - 1
    );
}
fn metric() {
    let mut r = BTreeMap::new();
    let mut a = BTreeMap::new();
    let mut quad = 0;
    for i in 0..11 {
        for j in i..11 {
            let mut w = Row::new();
            add(&mut w, i * 11 + j, 1);
            add(&mut w, j * 11 + i, 1);
            pivot(w.clone(), &mut r);
            pivot(w, &mut a);
            for k in 0..11 {
                let mut z = Row::new();
                for (p, u, v, c) in [(i, j, k, 1), (j, i, k, 1), (k, i, j, -1)] {
                    for (x, y) in [(u, v), (v, u)] {
                        add(&mut z, (p.min(x) * 11 + p.max(x)) * 11 + y, c);
                    }
                }
                assert_eq!(z, Row::from([((i * 11 + j) * 11 + k, 2)]));
                quad += 1;
            }
        }
    }
    for i in 0..11 {
        for j in i + 1..11 {
            let mut bad = a.clone();
            pivot(Row::from([(11 * i + j, 1), (11 * j + i, 1)]), &mut bad);
            assert_eq!(bad.len(), a.len());
            pivot(Row::from([(11 * i + j, 1), (11 * j + i, -1)]), &mut a);
        }
    }
    assert_eq!((r.len(), a.len(), quad), (66, 121, 726));
    println!(
        "metric rank 66; alternating complementary 55; 55 sign mutations; {} quadratic identities",
        quad
    );
}
fn main() {
    spin();
    metric();
}
