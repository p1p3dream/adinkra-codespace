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

fn allows(b: W, y: W) -> bool {
    (0..5).all(|i| b[i] >= y[i] && (b[i] - y[i]) % 2 == 0 && (i == 4 || y[i] >= b[i + 1]))
}
fn main() {
    let c = massive(exterior(0));
    let h = invert(&c);
    assert_eq!(res(&h), c);
    for parity in [0i64, 1] {
        let mut needs = Vec::new();
        for (&x, &n) in &h {
            if x[0] % 2 != parity || n >= 0 {
                continue;
            }
            let relevant: Vec<W> = (0..32u32)
                .filter(|k| k.count_ones() % 2 == 1)
                .map(|k| offset(x, k, 2))
                .filter(|y| dom(*y) && c.contains_key(y))
                .collect();
            println!("negative {x:?} {n} can use {relevant:?}");
            needs.push((-n, relevant));
        }
        let hi: Vec<W> = c
            .keys()
            .filter(|y| y[0] == 10 + parity && y[1] >= 4 - parity)
            .copied()
            .collect();
        println!("top row {hi:?}");
        needs.push((1, hi));
        if parity == 0 {
            for levs in [
                vec![[4, 0, 0, 0, 0], [4, 2, 0, 0, 0]],
                vec![[4, 2, 2, 2, 0], [4, 4, 4, 4, 0]],
            ] {
                let debt = -levs
                    .iter()
                    .map(|x| h.get(x).copied().unwrap_or(0))
                    .sum::<i64>();
                let mut rel = Vec::new();
                for x in c.keys() {
                    let u = invert(&C::from([(*x, 1)]));
                    let charge = -levs
                        .iter()
                        .map(|x| u.get(x).copied().unwrap_or(0))
                        .sum::<i64>();
                    for _ in 0..charge {
                        rel.push(*x);
                    }
                }
                println!("extra {debt} {rel:?}");
                if debt > 0 {
                    needs.push((debt, rel));
                }
            }
        }
        let targets: Vec<i64> = needs.iter().map(|(n, _)| *n).collect();
        let mut options = Map::new();
        let max = needs
            .iter()
            .flat_map(|(_, ys)| ys)
            .map(|x| x[0])
            .max()
            .unwrap();
        for a in (parity..=max).step_by(2) {
            for b in (parity..=a).step_by(2) {
                for d in (parity..=b).step_by(2) {
                    for e in (parity..=d).step_by(2) {
                        for f in (parity..=e).step_by(2) {
                            let w = [a, b, d, e, f];
                            let cover: Vec<i64> = needs
                                .iter()
                                .map(|(n, ys)| {
                                    i64::min(
                                        *n,
                                        ys.iter().filter(|y| allows(w, **y)).count() as i64,
                                    )
                                })
                                .collect();
                            if cover.iter().sum::<i64>() == 0 {
                                continue;
                            }
                            let z = (weyl(w, true), w);
                            let entry = options.entry(cover).or_insert(z);
                            *entry = (*entry).min(z);
                        }
                    }
                }
            }
        }
        let mut states = Map::from([(vec![0; needs.len()], (0i128, vec![]))]);
        for _ in 0..targets.iter().sum::<i64>() {
            for (cover, &(cost, w)) in &options {
                for (b, (v, mut xs)) in states.clone() {
                    let new: Vec<_> = (0..b.len())
                        .map(|i| targets[i].min(b[i] + cover[i]))
                        .collect();
                    xs.push(w);
                    let z = (v + cost, xs);
                    let entry = states.entry(new).or_insert(z.clone());
                    if *entry > z {
                        *entry = z;
                    }
                }
            }
        }
        let (cost, ys) = &states[&targets];
        println!("parity {parity} minimum {cost} {ys:?}");
        let kv: C = ys.iter().copied().map(|y| (y, 1)).collect();
        let cap = res(&kv);
        let cols: Vec<_> = cap
            .iter()
            .filter_map(|(&x, &n)| {
                if c.contains_key(&x) {
                    Some((x, n.min(c[&x])))
                } else {
                    None
                }
            })
            .collect();
        println!("cap {cols:?}");
        let mut count = 0;
        let mut best = None;
        for mut k in 0..cols.iter().map(|(_, n)| n + 1).product::<i64>() {
            let r: C = cols
                .iter()
                .map(|&(x, n)| {
                    let v = k % (n + 1);
                    k /= n + 1;
                    (x, v)
                })
                .filter(|z| z.1 != 0)
                .collect();
            let diff = invert(&r);
            if diff
                .iter()
                .any(|(y, n)| y[0] % 2 == parity && *n > h.get(y).copied().unwrap_or(0))
                || h.iter()
                    .any(|(y, n)| y[0] % 2 == parity && *n < diff.get(y).copied().unwrap_or(0))
            {
                continue;
            }
            count += 1;
            let debt: i128 = cap
                .iter()
                .map(|(&x, &n)| wt(x) * i128::from(n - r.get(&x).copied().unwrap_or(0)))
                .sum();
            if best.as_ref().is_none_or(|(a, _)| debt < *a) {
                best = Some((debt, r));
            }
        }
        println!("possible {count} best {best:?}");
    }
}
