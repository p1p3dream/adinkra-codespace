const P: i64 = 2147483647;
type Poly = Vec<i64>;
fn inv(x: i64) -> i64 {
    let (mut z, mut y) = (1, x);
    for i in 0..31 {
        if (P - 2) >> i & 1 != 0 {
            z = z * y % P;
        }
        y = y * y % P;
    }
    assert_eq!(z * x % P, 1);
    z
}
fn trim(a: &mut Poly) {
    while a.last() == Some(&0) {
        a.pop();
    }
}
fn div(mut a: Poly, b: &Poly) -> (Poly, Poly) {
    trim(&mut a);
    let z = inv(*b.last().unwrap());
    let mut q = vec![0; a.len().saturating_add(1).saturating_sub(b.len())];
    while a.len() >= b.len() {
        let j = a.len() - b.len();
        let x = a[a.len() - 1] * z % P;
        q[j] = x;
        for (i, &v) in b.iter().enumerate() {
            a[i + j] = (a[i + j] - v * x).rem_euclid(P);
        }
        trim(&mut a);
    }
    (q, a)
}
fn gcd(mut a: Poly, mut b: Poly) -> Poly {
    trim(&mut b);
    while !b.is_empty() {
        let r = div(a, &b).1;
        a = b;
        b = r;
    }
    let z = inv(*a.last().unwrap());
    for x in &mut a {
        *x = *x * z % P;
    }
    a
}
use std::collections::{BTreeMap as M, BTreeSet as S};
type W = [i64; 5];
type Cap = M<W, i64>;
fn nums(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|s| !s.is_empty())
        .map(|s| s.parse().unwrap())
        .collect()
}
fn w(a: &[i64]) -> W {
    a[..5].try_into().unwrap()
}
fn prices() -> (Cap, M<W, Cap>) {
    let mut lo = M::new();
    let mut rows = M::new();
    for s in include_str!("c1_prices.log").lines() {
        let a = nums(s);
        if s.starts_with("bound ") {
            lo.insert(w(&a), a[8]);
        } else {
            rows.insert(w(&a), a[5..].chunks(6).map(|z| (w(z), z[5])).collect());
        }
    }
    assert_eq!((lo.len(), rows.len()), (166, 792));
    (lo, rows)
}
fn constrain(lo: &mut Cap, hi: &mut Cap, rows: &M<W, Cap>) -> Option<(W, i64)> {
    loop {
        let mut changed = false;
        for (&u, v) in rows {
            let mut best = if [[0; 5], [2, 2, 0, 0, 0], [1; 5]].contains(&u) {
                1
            } else {
                0
            };
            for (j, &x) in v {
                best += x * if x > 0 { hi[j] } else { lo[j] };
            }
            if best < 0 {
                return Some((u, best));
            }
            for (j, &x) in v {
                let z = best / x.abs();
                if hi[j] - lo[j] > z {
                    changed = true;
                    if x > 0 {
                        lo.insert(*j, hi[j] - z);
                    } else {
                        hi.insert(*j, lo[j] + z);
                    }
                }
            }
        }
        if !changed {
            return None;
        }
    }
}
fn split<'a>(pol: impl Iterator<Item = &'a Poly>) -> S<Poly> {
    let mut pieces = S::<Poly>::new();
    for d in pol {
        let mut d = d.clone();
        while d.len() > 1 {
            if d.len() < 2 {
                continue;
            }
            let der = (1..d.len()).map(|i| i as i64 * d[i] % P).collect();
            let rem = gcd(d.clone(), der);
            let mut left = div(d, &rem).0;
            d = rem;
            for p in pieces.clone() {
                let g = gcd(left.clone(), p.clone());
                if g.len() > 1 {
                    pieces.remove(&p);
                    let q = div(p, &g).0;
                    if q.len() > 1 {
                        pieces.insert(q);
                    }
                    left = div(left, &g).0;
                    pieces.insert(g);
                }
            }
            if left.len() > 1 {
                pieces.insert(left);
            }
        }
    }
    pieces
}
fn ord(v: &Poly, f: &Poly) -> i64 {
    if f.len() < 2 {
        return 0;
    }
    let mut a = v.clone();
    let mut n = 0;
    while a.len() >= f.len() {
        let (q, r) = div(a, f);
        if !r.is_empty() {
            break;
        }
        n += 1;
        a = q;
    }
    n
}
fn pure(id: i64) -> M<Poly, Cap> {
    let mut pol = M::new();
    let mut inf = Cap::new();
    for s in include_str!("c1_lines.log")
        .lines()
        .chain(include_str!("c1_partial.log").lines())
        .filter(|s| s.starts_with("pencil ") || s.starts_with("infty "))
    {
        let a = nums(s);
        if a[0] != id {
            continue;
        }
        let u = w(&a[1..]);
        if s.starts_with("infty ") {
            inf.insert(u, a[7]);
            continue;
        }
        let p = a[8..a.len() - 1].to_vec();
        let k = if let Some((k, r, v)) = pol.remove(&u) {
            assert_eq!((r, v), (a[6], vec![]));
            k
        } else {
            a[6]
        };
        pol.insert(u, (k, a[7], p));
    }
    assert_eq!((pol.len(), inf.len()), (166, 166));
    let mut ret = M::from([(vec![], inf)]);
    let mut factors = split(pol.values().map(|a| &a.2));
    factors.insert(vec![1]);
    for f in factors {
        let mut cap = Cap::new();
        for (&u, (k, r, p)) in &pol {
            assert!(!p.is_empty());
            cap.insert(u, k - r + ord(p, &f));
        }
        ret.insert(f, cap);
    }
    ret
}
