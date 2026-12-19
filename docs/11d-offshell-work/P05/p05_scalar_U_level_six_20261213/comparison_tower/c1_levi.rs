use std::collections::BTreeMap as M;
type W = [i32; 5];
fn load(f: &str) -> M<W, i64> {
    let mut m = M::new();
    for l in std::fs::read_to_string(f).unwrap().lines() {
        if !l.contains("dim=") {
            continue;
        }
        let s = l.split('[').nth(1).unwrap().split(']').next().unwrap();
        let w = s
            .split(", ")
            .map(|v| v.parse().unwrap())
            .collect::<Vec<i32>>()
            .try_into()
            .unwrap();
        let n = if l.contains("mult=") {
            l.split("mult=").nth(1).unwrap().parse().unwrap()
        } else {
            1
        };
        *m.entry(w).or_insert(0) += n;
    }
    m
}
fn sort(mut v: W, b: bool) -> (W, i64) {
    let mut f = 1;
    let mut m = 1;
    for i in 0..5 {
        if v[i] < 0 {
            m = -m;
            v[i] = -v[i]
        }
        if b && v[i] == 0 {
            return (v, 0);
        }
        for j in 0..i {
            if v[j] == v[i] {
                return (v, 0);
            }
            if v[j] < v[i] {
                f = -f
            }
        }
    }
    v.sort();
    v.reverse();
    if b {
        f *= m
    } else {
        v[4] *= m as i32
    }
    (v, f)
}
type Ch = M<W, i64>;
fn plus(c: &mut Ch, w: W, n: i64) {
    *c.entry(w).or_default() += n;
}
fn wt(i: usize) -> W {
    std::array::from_fn(|j| if i >> j & 1 == 0 { -1 } else { 1 })
}
fn sum(a: W, b: W) -> W {
    std::array::from_fn(|j| a[j] + b[j])
}
fn prod(f: &Ch, y: &Ch) -> Ch {
    let rho = [8, 6, 4, 2, 0];
    let mut c = Ch::new();
    for (&v, &a) in f {
        for (&w, &b) in y {
            let (u, t) = sort(sum(sum(v, rho), w), false);
            if t != 0 {
                plus(&mut c, std::array::from_fn(|i| u[i] - rho[i]), t * a * b);
            }
        }
    }
    c.retain(|_, v| *v != 0);
    c
}
fn numerator(a: W, h: W) -> Ch1 {
    fn rec(a: W, h: W, i: usize, used: usize, e: i32, s: i64, out: &mut Ch1) {
        if i == 5 {
            *out.entry(e).or_default() += s;
            return;
        }
        for j in 0..5 {
            if used >> j & 1 == 0 {
                let u = if (used >> (j + 1)).count_ones() % 2 == 1 {
                    -s
                } else {
                    s
                };
                for sign in [-1, 1] {
                    rec(
                        a,
                        h,
                        i + 1,
                        used | 1 << j,
                        e + sign * a[j] * h[i],
                        u * sign as i64,
                        out,
                    );
                }
            }
        }
    }
    let mut r = Ch1::new();
    rec(a, h, 0, 0, 0, 1, &mut r);
    r.retain(|_, x| *x != 0);
    r
}
type Ch1 = M<i32, i64>;
fn levels(big: i32) -> Ch1 {
    let rho = [9, 7, 5, 3, 1];
    let h = std::array::from_fn(|i| rho[i] + if i < 4 { big } else { 0 });
    let mut a = numerator(sum(rho, [5, 5, 1, 1, 1]), h);
    let b = numerator(rho, h);
    let j = *b.keys().last().unwrap();
    assert_eq!(b[&j], 1);
    let mut r = Ch1::new();
    while let Some((&k, &v)) = a.last_key_value() {
        assert!(v > 0 && k >= 0);
        let e = k - j;
        let g = (e + big / 2).div_euclid(big);
        assert!((g * big - e).abs() <= 5 * 9 + 5 * 7 + 5 + 3 + 1);
        *r.entry(g).or_default() += v;
        for (&i, &y) in &b {
            let idx = i + e;
            let z = a.entry(idx).or_default();
            *z -= v * y;
            if *z == 0 {
                a.remove(&idx);
            }
        }
    }
    r
}
fn main() {
    let a = levels(256);
    assert_eq!(a, levels(300));
    assert_eq!(a.values().sum::<i64>(), 24960);
    assert_eq!(a.range(..=-8).map(|(_, v)| v).sum::<i64>(), 1060);
    println!("{a:?}");
}
