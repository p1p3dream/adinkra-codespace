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
    let mut charges = Ch::new();
    let mut total = 0;
    for (cuts, price) in [
        (vec!["40000", "42000"], 275),
        (vec!["42220", "44440"], 4290),
        (vec!["44440"], 28314),
        (vec!["33331"], 4224),
        (vec!["b1111"], 457600),
    ] {
        let debt = -cuts
            .iter()
            .map(|s| h.get(&w(s)).copied().unwrap_or_default())
            .sum::<i128>();
        assert!(debt > 0);
        total += debt * price;
        for &v in c.keys() {
            let u = up(Ch::from([(v, 1)]));
            let count = -cuts
                .iter()
                .map(|s| u.get(&w(s)).copied().unwrap_or(0))
                .sum::<i128>();
            if count > 0 {
                *charges.entry(v).or_default() += price * count;
            }
        }
    }
    for &v in c.keys() {
        if v[0] == 10 && v[1] >= 4 {
            *charges.entry(v).or_default() += 91410;
        }
    }
    total += 91410;
    let mut n = 0;
    let mut failures = 0;
    for p in [0, 1] {
        for a in (p..=10 + p).step_by(2) {
            for b in (p..=a).step_by(2) {
                for d in (p..=b).step_by(2) {
                    for e in (p..=d).step_by(2) {
                        for f in (p..=e).step_by(2) {
                            let x = [a, b, d, e, f];
                            let cost = dim(x);
                            let ask = br(x)
                                .iter()
                                .map(|y| charges.get(y).copied().unwrap_or(0))
                                .sum::<i128>();
                            n += 1;
                            if ask >= cost {
                                println!("tight or excess {x:?} {ask} {cost}");
                            }
                            if ask > cost {
                                failures += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    println!("{n} checked; {failures} failures; dual {total}");
    assert_eq!(failures, 0);
}
