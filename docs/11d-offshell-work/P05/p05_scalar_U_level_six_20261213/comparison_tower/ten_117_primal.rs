// A second certificate using only the archived B5 column, no spinor enumeration.
use std::collections::{BTreeMap as M, BTreeSet as Set};
type W = [i128; 5];
type Ch = M<W, i128>;
// Finite character comparison. No evaluation of any physical map.
fn gcd(mut x: i128, mut y: i128) -> i128 {
    while y != 0 {
        (x, y) = (y, x % y);
    }
    x
}
fn dim(w: W) -> i128 {
    let r = [9, 7, 5, 3, 1];
    let mut n = 1;
    let mut d = 1;
    for i in 0..5 {
        let x = w[i] + r[i];
        n *= x;
        d *= r[i];
        for j in 0..i {
            let y = w[j] + r[j];
            n *= y * y - x * x;
            d *= r[j] * r[j] - r[i] * r[i];
        }
        let g = gcd(n, d);
        n /= g;
        d /= g;
    }
    assert_eq!(d, 1);
    n
}

fn w(t: &str) -> W {
    t.chars()
        .map(|c| c.to_digit(16).unwrap() as i128)
        .collect::<Vec<_>>()
        .try_into()
        .unwrap()
}
fn br(x: W) -> Vec<W> {
    let mut a = vec![[0; 5]];
    for i in 0..5 {
        let mut b = Vec::new();
        for y in a {
            for v in (if i < 4 { x[i + 1] } else { x[i] % 2 }..=x[i]).step_by(2) {
                let mut z = y;
                z[i] = v;
                b.push(z);
            }
        }
        a = b;
    }
    a
}
fn res(a: &Ch) -> Ch {
    let mut b = Ch::new();
    for (&x, &n) in a {
        for y in br(x) {
            *b.entry(y).or_default() += n;
        }
    }
    b.retain(|_, n| *n != 0);
    b
}
fn up(mut x: Ch) -> Ch {
    let mut y = Ch::new();
    while let Some((v, n)) = x.pop_last() {
        if n == 0 {
            continue;
        }
        y.insert(v, n);
        for b in br(v) {
            if b != v {
                *x.entry(b).or_default() -= n;
            }
        }
    }
    y
}
fn main() {
    let mut h = Ch::new();
    for l in include_str!("c1_prices.log")
        .lines()
        .filter(|l| l.starts_with("price "))
    {
        let f: Vec<i128> = l
            .split(|c: char| !c.is_ascii_digit() && c != '-')
            .filter(|s| !s.is_empty())
            .map(|s| s.parse().unwrap())
            .collect();
        for field in f[5..].chunks_exact(6) {
            if field[..5] == w("33111") {
                assert!(h.insert(f[..5].try_into().unwrap(), field[5]).is_none());
            }
        }
    }
    let c = res(&h);
    assert!(c.values().all(|n| *n > 0));
    assert_eq!(up(c.clone()), h);
    assert_eq!(h.iter().map(|(&x, &n)| dim(x) * n).sum::<i128>(), 73400320);
    println!("{} B5 rows -> {} sign-grouped D5 types", h.len(), c.len());

    fn size(x: W) -> i128 {
        let r = [8, 6, 4, 2, 0];
        let mut n = 1;
        let mut d = 1;
        for j in 1..5 {
            for i in 0..j {
                n *= (r[i] + x[i]).pow(2) - (r[j] + x[j]).pow(2);
                d *= r[i] * r[i] - r[j] * r[j];
                let g = gcd(n, d);
                n /= g;
                d /= g;
            }
        }
        assert_eq!(d, 1);
        n * (if x[4] > 0 { 2 } else { 1 })
    }
    let mut g = Ch::new();
    let mut q = Ch::new();
    for (s, n, price) in [
        ("20000", 1, 10),
        ("31111", 2, 288),
        ("33331", 1, 3168),
        ("40000", 3, 64),
        ("42220", 1, 1782),
        ("44440", 1, 10692),
        ("51111", 1, 1728),
        ("a0000", 1, 1782),
        ("b1111", 1, 41184),
    ] {
        g.insert(w(s), n);
        q.insert(w(s), price);
    }
    let p: i128 = g.iter().map(|(&x, &n)| size(x) * n).sum();
    let d: i128 = h
        .iter()
        .map(|(x, &n)| -q.get(x).copied().unwrap_or(0) * n)
        .sum();
    assert_eq!((p, d), (58672, 58672));
    let mut j = c.clone();
    for (x, n) in &g {
        *j.entry(*x).or_default() += n;
    }
    let m = up(j.clone());
    assert!(m.values().all(|n| *n > 0));
    assert_eq!(res(&m), j);
    // Verify directly by triangular branching, allowing every dominant y
    // up to the dual support plus 2, not only weights occurring in j.
    let mut checked = 0;
    let mut tight = Set::new();
    // Only need coefficients with positive pairing. Compute transpose-inverse
    // by triangularity via scalar recurrence e_v + lower interlacers.
    let mut prices = Ch::new();
    for a in 0..=13 {
        for b in (a % 2..=a).step_by(2) {
            for t in (a % 2..=b).step_by(2) {
                for u in (a % 2..=t).step_by(2) {
                    for v in (a % 2..=u).step_by(2) {
                        let x = [a, b, t, u, v];
                        let mut price = q.get(&x).copied().unwrap_or(0);
                        for y in br(x) {
                            if y != x {
                                price -= prices[&y];
                            }
                        }
                        prices.insert(x, price);
                        assert!(price <= size(x));
                        checked += 1;
                        if price == size(x) {
                            tight.insert(x);
                        }
                    }
                }
            }
        }
    }
    println!(
        "gauge: {checked} integral columns checked, {} tight, minimum {d}",
        tight.len()
    );
    assert_eq!(tight, g.keys().copied().collect());
    let k: Ch = ["44444", "42222", "60000", "a4000", "33333", "b3111"]
        .iter()
        .map(|s| (w(s), 1))
        .collect();
    let kr = res(&k);
    let mut a = c.clone();
    for s in "00000 20000 22220 22222 42000 42222 44000 44442 44444 60000 60000 80000 84000 a2000 a4000 33111 33333 51111 53111 71111 91111 93111 b3111".split_whitespace(){*a.get_mut(&w(s)).unwrap()-=1;}
    a.retain(|_, n| *n != 0);
    assert!(a.values().all(|n| *n > 0));
    let lift = up(a.clone());
    assert!(lift.values().all(|n| *n > 0));
    assert_eq!(res(&lift), a);
    let mut j = a;
    for (&x, &n) in &kr {
        *j.entry(x).or_default() += n;
    }
    for (&x, &n) in &c {
        *j.get_mut(&x).unwrap() -= n;
    }
    assert!(j
        .iter()
        .all(|(x, &n)| n >= 0 && n <= kr.get(x).copied().unwrap_or(0)));
    let kdim: i128 = k.keys().map(|&x| dim(x)).sum();
    assert_eq!(kdim, 586663);
    let delta: i128 = j.iter().map(|(&x, &n)| size(x) * n).sum();
    println!(
        "invisible: {} with d={delta}; both primal certificates checked",
        kdim
    );
}
