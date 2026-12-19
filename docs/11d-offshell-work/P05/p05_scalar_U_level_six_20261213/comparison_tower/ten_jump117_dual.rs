// Actual massive multiplicity, reconstructed from spinor weights.
use std::collections::{BTreeMap as Map, BTreeSet as Set};
type W = [i64; 5];
type C = Map<W, i64>;
const R: W = [8, 6, 4, 2, 0];
// Independent signed dimension sum, no tables and no intermediate decomposition.
fn weyl<const N: usize>(w: [i64; N], b: bool) -> i128 {
    let mut num = 1i128;
    let mut den = 1i128;
    for i in 0..N {
        let r = 2 * (N - i - 1) as i128 + b as i128;
        let x = r + w[i] as i128;
        if b {
            num *= x;
            den *= r;
        }
        for j in 0..i {
            let s = 2 * (N - j - 1) as i128 + b as i128;
            let y = s + w[j] as i128;
            num *= y * y - x * x;
            den *= s * s - r * r;
        }
    }
    assert_eq!(num % den, 0);
    num / den
}

fn wt(x: W) -> i128 {
    weyl(x, false) * if x[4] > 0 { 2 } else { 1 }
}
fn dom(x: W) -> bool {
    x[4] >= 0 && x.windows(2).all(|a| a[0] >= a[1])
}
fn offset(x: W, k: u32, s: i64) -> W {
    std::array::from_fn(|j| x[j] + s * ((k >> j) & 1) as i64)
}
fn exterior(half: u32) -> C {
    let mut c = C::from([([0; 5], 1)]);
    for k in (0..32u32).filter(|k| k.count_ones() % 2 == half) {
        for (x, m) in c.clone() {
            *c.entry(std::array::from_fn(|j| {
                x[j] + if k >> j & 1 == 0 { 1 } else { -1 }
            }))
            .or_default() += m;
        }
    }
    assert_eq!(c.values().sum::<i64>(), 65536);
    c
}
fn massive(a: C) -> C {
    let mut c = C::new();
    for (x, n) in a {
        for s in [-1, 1] {
            let mut b: W = std::array::from_fn(|i| x[i] + R[i] + [3, 3, 1, 1, s][i]);
            let minus = b.iter().filter(|&&v| v < 0).count() % 2 == 1;
            let mut v = n;
            for j in 0..5 {
                for i in 0..j {
                    if b[i].abs() < b[j].abs() {
                        b.swap(i, j);
                        v = -v;
                    }
                }
            }
            if b.windows(2).any(|p| p[0].abs() == p[1].abs()) {
                continue;
            }
            let mut w: W = std::array::from_fn(|j| b[j].abs() - R[j]);
            if minus {
                w[4] *= -1;
            }
            *c.entry(w).or_default() += v;
        }
    }
    c.retain(|_, n| *n != 0);
    for (&x, &n) in &c {
        assert!(n > 0);
        let mut y = x;
        y[4] *= -1;
        assert_eq!(c[&y], n);
    }
    c.retain(|x, _| x[4] >= 0);
    c
}
fn invert(c: &C) -> C {
    let mut h = C::new();
    for (&x, &n) in c {
        for k in 0..32u32 {
            let y = offset(x, k, -2);
            if dom(y) {
                *h.entry(y).or_default() += n * if k.count_ones() % 2 == 0 { 1 } else { -1 };
            }
        }
    }
    h.retain(|_, n| *n != 0);
    h
}
fn res(h: &C) -> C {
    let mut c = C::new();
    for (&[a, b, d, e, f], &n) in h {
        for i in (b..=a).step_by(2) {
            for j in (d..=b).step_by(2) {
                for k in (e..=d).step_by(2) {
                    for l in (f..=e).step_by(2) {
                        for m in (f % 2..=f).step_by(2) {
                            *c.entry([i, j, k, l, m]).or_default() += n;
                        }
                    }
                }
            }
        }
    }
    c.retain(|_, n| *n != 0);
    c
}
fn main() {
    let a = exterior(0);
    assert_eq!(a, exterior(1));
    let c = massive(a);
    let h = invert(&c);
    assert_eq!(res(&h), c);
    assert_eq!(
        c.iter().map(|(&x, &n)| wt(x) * i128::from(n)).sum::<i128>(),
        73400320
    );

    let mut slack = h.clone();
    let mut g = C::new();
    while let Some((&x, &n)) = slack.iter().rev().find(|(_, n)| **n < 0) {
        assert!(g.insert(x, -n).is_none());
        for (y, m) in invert(&C::from([(x, -n)])) {
            *slack.entry(y).or_default() += m;
        }
    }
    let mut bills = Map::<W, i128>::new();
    let mut debt = 0;
    for (&x, &n) in &g {
        let price = wt(x) - bills.get(&x).copied().unwrap_or(0);
        println!("{x:?} jump {n} dim {} dual {price}", wt(x));
        assert!(price >= 0);
        debt += price * i128::from(-h.get(&x).copied().unwrap_or(0));
        for k in 0..32u32 {
            let y = offset(x, k, 2);
            if dom(y) {
                *bills.entry(y).or_default() += if k.count_ones() % 2 == 0 {
                    price
                } else {
                    -price
                };
            }
        }
    }
    slack.retain(|_, n| *n > 0);
    let mut r = res(&slack);
    for (&x, &n) in &g {
        *r.get_mut(&x).unwrap() -= n;
    }
    r.retain(|_, n| *n != 0);
    assert_eq!(r, c);
    for (&x, &n) in &bills {
        if n > wt(x) {
            println!("excess {x:?} {n} > {}", wt(x));
        }
    }
    println!(
        "primal {} dual {debt}",
        g.iter().map(|(&x, &n)| wt(x) * i128::from(n)).sum::<i128>()
    );
    assert!(bills.iter().all(|(&x, &n)| n <= wt(x)));
    assert_eq!(
        debt,
        g.iter().map(|(&x, &n)| wt(x) * i128::from(n)).sum::<i128>()
    );
    println!("minimum at character level {debt}");
}
