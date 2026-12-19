// Independent inverse branching: no B5 Weyl product or short-root fold.
use std::collections::BTreeMap as Map;
type W = [i32; 5];
type C = Map<W, i64>;
fn put(c: &mut C, x: W, v: i64) {
    *c.entry(x).or_default() += v;
}
fn plus(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn dim(x: W) -> i64 {
    let d = |x: W| {
        let mut n = 1i128;
        for i in 0..5 {
            for j in 0..i {
                n *= i128::from(x[j] * x[j] - x[i] * x[i]);
            }
        }
        n
    };
    let r = [8, 6, 4, 2, 0];
    let a = d(plus(x, r));
    let b = d(r);
    assert_eq!(a % b, 0);
    (a / b).try_into().unwrap()
}
fn lower(i: usize, y: &mut W, x: W, c: &mut C, m: i64) {
    if i == 5 {
        put(c, *y, -m);
        return;
    }
    let z = if i == 4 { -x[i] } else { x[i + 1] };
    for v in (z..=x[i]).step_by(2) {
        y[i] = v;
        lower(i + 1, y, x, c, m);
    }
}
fn lift(mut c: C) -> C {
    let mut z = C::new();
    while let Some((&w, &n)) = c.last_key_value() {
        if n == 0 {
            c.remove(&w);
            continue;
        }
        assert!(w[4] >= 0);
        put(&mut z, w, n);
        lower(0, &mut [0; 5], w, &mut c, n);
        assert_eq!(c[&w], 0);
    }
    z
}
fn d_highest(a: W) -> Option<(W, i64)> {
    let mut w = a.map(i32::abs);
    let mut sign = 1;
    for i in 1..5 {
        for j in (1..=i).rev() {
            if w[j - 1] == w[j] {
                return None;
            }
            if w[j - 1] > w[j] {
                break;
            }
            w.swap(j, j - 1);
            sign *= -1;
        }
    }
    if a.iter().filter(|&&x| x < 0).count() % 2 == 1 {
        w[4] *= -1;
    }
    Some((plus(w, [-8, -6, -4, -2, 0]), sign))
}
fn product(s: &C, w: W) -> C {
    let mut d = C::new();
    for (&v, &n) in s {
        if let Some((u, k)) = d_highest(plus(plus(w, [8, 6, 4, 2, 0]), v)) {
            put(&mut d, u, n * k)
        }
    }
    assert!(d.values().all(|&x| x >= 0));
    d
}
fn price(w: W) -> i64 {
    dim(w) * if w[4] == 0 { 1 } else { 2 }
}
fn main() {
    let mut s = vec![C::new(); 9];
    let mut f = C::new();
    for v in 0..65536u32 {
        let mut w = [0; 5];
        for i in (0..32u32).filter(|i| i.count_ones() % 2 == 0) {
            if v >> (i / 2) & 1 == 1 {
                w = plus(w, std::array::from_fn(|j| 2 * ((i >> j) & 1) as i32 - 1));
            }
        }
        put(&mut f, w, 1);
        let d = v.count_ones() as usize;
        if let Some((t, z)) = d_highest(plus(w, [8, 6, 4, 2, 0])) {
            put(&mut s[d.min(16 - d)], t, z);
        }
    }
    let mut base = C::new();
    let mut list = vec![];
    for (j, c) in s.iter().enumerate() {
        let mut a = C::new();
        for (&w, &b) in c {
            if b == 0 {
                continue;
            }
            assert!(b > 0);
            for (x, v) in product(&f, w) {
                put(&mut a, x, b * v);
            }
        }
        let size = a.iter().map(|(&x, &v)| v * dim(x)).sum::<i64>();
        for (&x, &v) in &a {
            put(&mut base, x, v);
        }
        a.retain(|_, v| *v != 0);
        println!("class {j} types {} size {size}", a.len());
        list.push(lift(a));
    }
    assert_eq!(base.iter().map(|(&x, &v)| v * dim(x)).sum::<i64>(), 1 << 32);
    let total = lift(base);
    assert!(total.values().all(|&x| x >= 0));
    let mut worst = (i64::MAX, 0);
    for mask in 1..511 {
        let mut v = C::new();
        for i in 0..9 {
            if mask >> i & 1 != 0 {
                for (&x, &z) in &list[i] {
                    put(&mut v, x, z)
                }
            }
        }
        let mut cuts = vec![];
        for (&w, &b) in &v {
            let cap = total.get(&w).copied().unwrap_or(0);
            if (0..=cap).contains(&b) {
                continue;
            }
            let deficit = if b < 0 { -b } else { b - cap };
            let slots = (0..32u32)
                .filter(|u| u.count_ones() % 2 == u32::from(b > 0))
                .map(|u| plus(w, std::array::from_fn(|i| 2 * ((u >> i) & 1) as i32)))
                .filter(|z| z.windows(2).all(|c| c[0] >= c[1]))
                .collect::<Vec<_>>();
            let floor = slots.iter().copied().map(price).min().unwrap();
            cuts.push((deficit, floor, w, slots));
        }
        let mut best = (0, vec![]);
        for mode in 0..4 {
            cuts.sort_by_key(|(n, f, w, _)| {
                (
                    match mode {
                        0 => -*n,
                        1 => -*f,
                        2 => -*n * *f,
                        _ => 0,
                    },
                    *w,
                )
            });
            let mut rem = C::new();
            let mut z = 0;
            let mut cert = vec![];
            for (n, _, w, slots) in &cuts {
                let c = slots
                    .iter()
                    .map(|&x| *rem.entry(x).or_insert_with(|| price(x)))
                    .min()
                    .unwrap();
                if c == 0 {
                    continue;
                }
                z += n * c;
                cert.push((*w, *n, c));
                for &x in slots {
                    put(&mut rem, x, -c);
                }
            }
            assert!(rem.values().all(|&x| x >= 0));
            if z > best.0 {
                best = (z, cert)
            }
            if z >= 29062 {
                break;
            }
        }
        println!("mask {mask} dual {} {:?}", best.0, best.1);
        worst = worst.min((best.0, mask));
    }
    println!("least {worst:?}");
}
