use num_bigint::BigInt as I;
use num_integer::Integer;
use num_traits::{One, Signed, Zero};
use std::collections::BTreeMap as M;
type Z = M<usize, I>;
type Basis = M<usize, Z>;
type Poly = Vec<I>;
fn primitive(z: &mut Z) {
    z.retain(|_, v| !v.is_zero());
    let g = z.values().fold(I::zero(), |g, y| g.gcd(y));
    if !g.is_zero() && !g.is_one() {
        for v in z.values_mut() {
            *v /= &g;
        }
    }
}
fn reduce(rows: Vec<Z>, cost: &mut usize) -> Basis {
    let mut b = Basis::new();
    let mut rows = rows;
    rows.sort_by_key(|r| r.len());
    for mut r in rows {
        primitive(&mut r);
        while let Some((&i, x)) = r.first_key_value() {
            if let Some(t) = b.get(&i) {
                *cost += t.len();
                assert!(*cost < 15000000);
                let f = &t[&i];
                let g = f.gcd(x);
                let (l, m) = (f / &g, x / &g);
                for v in r.values_mut() {
                    *v *= &l;
                }
                for (&j, v) in t {
                    *r.entry(j).or_default() -= &m * v;
                }
                primitive(&mut r);
            } else {
                b.insert(i, r);
                break;
            }
        }
    }
    b
}
fn norm(mut p: Poly) -> Poly {
    while p.last().is_some_and(|v| v.is_zero()) {
        p.pop();
    }
    if let Some(x) = p.last() {
        let mut g = p.iter().fold(I::zero(), |a, b| a.gcd(b));
        if x.is_negative() {
            g = -g;
        }
        for v in &mut p {
            *v /= &g;
        }
    }
    p
}
fn gcd(mut a: Poly, mut b: Poly) -> Poly {
    a = norm(a);
    b = norm(b);
    while !b.is_empty() {
        while a.len() >= b.len() {
            let d = a.len() - b.len();
            let x = a.last().unwrap().clone();
            for v in &mut a {
                *v *= b.last().unwrap();
            }
            for (i, v) in b.iter().enumerate() {
                a[d + i] -= v * &x;
            }
            a = norm(a);
        }
        std::mem::swap(&mut a, &mut b);
    }
    a
}
fn det(matrix: &[[Z; 2]], cols: &[usize], indices: &[usize]) -> Poly {
    let n = cols.len();
    let mut dp = vec![vec![I::zero(); n + 1]; 1 << n];
    dp[0][0] = I::one();
    for mask in 1usize..1 << n {
        let k = mask.count_ones() as usize;
        for j in 0..n {
            if mask >> j & 1 == 0 {
                continue;
            }
            let neg = (mask >> (j + 1)).count_ones() % 2 == 1;
            let prev = mask ^ (1 << j);
            for s in 0..2 {
                if let Some(c) = matrix[indices[k - 1]][s].get(&cols[j]) {
                    for t in 0..k {
                        let v = c * &dp[prev][t];
                        if neg {
                            dp[mask][t + s] -= v;
                        } else {
                            dp[mask][t + s] += v;
                        }
                    }
                }
            }
        }
    }
    norm(dp.pop().unwrap())
}
fn main() {
    for j in 0..4 {
        for l in std::fs::read_to_string(format!("t-h{j}.log"))
            .unwrap()
            .lines()
            .filter(|l| l.starts_with("tail "))
        {
            let (head, r) = l.split_once(" {").unwrap();
            let d = head
                .split_whitespace()
                .nth(7)
                .unwrap()
                .parse::<usize>()
                .unwrap();
            let mut rows = vec![];
            for row in r.trim_end_matches('}').split("}, ") {
                let (_, s) = row.split_once(": {").unwrap();
                let mut pair = [Z::new(), Z::new()];
                for e in s.split(", ") {
                    let (i, v) = e.split_once(": ").unwrap();
                    let i = i.parse::<usize>().unwrap();
                    pair[i % 2].insert(i / 2, v.parse().unwrap());
                }
                rows.push(pair);
            }
            let mut cost = 0;
            let stack = reduce(rows.iter().flatten().cloned().collect(), &mut cost);
            let cols = stack.keys().copied().collect::<Vec<_>>();
            assert_eq!(d, cols.len());
            let mut base = vec![];
            let mut pick = vec![];
            for (i, p) in rows.iter().enumerate() {
                let mut test = base.clone();
                test.push(p[0].clone());
                if reduce(test.clone(), &mut cost).len() > base.len() {
                    base = test;
                    pick.push(i);
                }
            }
            assert_eq!(d, pick.len());
            let mut g = det(&rows, &cols, &pick);
            assert!(!g[0].is_zero());
            for k in 0..rows.len() {
                if pick.contains(&k) {
                    continue;
                }
                for i in 0..d {
                    let mut test = pick.clone();
                    test[i] = k;
                    g = gcd(g, det(&rows, &cols, &test));
                }
            }
            println!(
                "{} dim {d} gcd {g:?} cost {cost}",
                head.split_once(" gap").unwrap().0
            );
        }
    }
}
