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
fn coeff(x: &Ch, k: W) -> i64 {
    let r = [8, 6, 4, 2, 0];
    let mut v = 0;
    for mask in 0u32..32 {
        let z = std::array::from_fn(|i| r[i] + k[i] + 2 * (mask >> i & 1) as i32);
        let (u, t) = sort(z, false);
        if t == 0 {
            continue;
        }
        v += t
            * if mask.count_ones() % 2 == 0 { 1 } else { -1 }
            * x.get(&std::array::from_fn(|i| u[i] - r[i]))
                .copied()
                .unwrap_or(0);
    }
    v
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
    let mut a = numerator(sum(rho, [5, 3, 1, 1, 1]), h);
    let b = numerator(rho, h);
    let j = *b.keys().last().unwrap();
    assert_eq!(b[&j], 1);
    let mut r = Ch1::new();
    while let Some((&k, &v)) = a.last_key_value() {
        assert!(v > 0 && k >= 0);
        let e = k - j;
        let g = (e + big / 2).div_euclid(big);
        assert!((g * big - e).abs() <= 5 * 9 + 3 * 7 + 5 + 3 + 1);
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
fn ints(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|k| !k.is_empty())
        .map(|k| k.parse().unwrap())
        .collect()
}
fn w(v: &[i64]) -> W {
    std::array::from_fn(|j| v[j] as i32)
}
fn main() {
    let t = levels(200);
    assert_eq!(t, levels(256));
    assert_eq!(t.values().sum::<i64>(), 10240);
    let n = t.range(..=-6).map(|(_, x)| x).sum::<i64>();
    assert_eq!(n, 912);
    let log = std::fs::read_to_string("jlow.log").unwrap();
    let p: Vec<_> = log
        .lines()
        .take_while(|s| !s.starts_with("extra 10240 "))
        .collect();
    assert_eq!(p[p.len() - 9], "output 912 raises 904");
    assert!(log.contains("extra 10240 probes 8"));
    println!("B5 53111 first-four levels {t:?}; first three {n}=904+8");
    let mut f0 = Ch::from([([0; 5], 1)]);
    for a in 0usize..32 {
        if a.count_ones() % 2 == 0 {
            for (v, b) in f0.clone() {
                plus(&mut f0, sum(v, wt(a)), b);
            }
        }
    }
    let mut support = Ch::new();
    let mut rates = Ch::new();
    let mut count = 0;
    for l in include_str!("j10240.log").lines() {
        let a = ints(l);
        if a[7] != 0 {
            support.insert(w(&a), a[7]);
        } else {
            support.remove(&w(&a));
        }
    }
    for l in include_str!("jratio.log").lines() {
        let a = ints(l);
        let d = a[5] as usize;
        let mut m = vec![vec![0; 2 * d]; d];
        let b = &a[6..a.len() - 1];
        let mut i = 0;
        for r in 0..d {
            assert_eq!(b[i], (r + d) as i64);
            i += 1;
            for j in 0..=r {
                if b[i] != j as i64 {
                    continue;
                }
                m[r][j] = b[i + 1];
                i += 2;
            }
            for j in 0..=r {
                if b[i] != (j + d) as i64 {
                    continue;
                }
                m[r][j + d] = b[i + 1];
                i += 2;
            }
            assert!(m[r][r] != 0);
            for j in 0..d {
                assert_eq!(26 * m[r][j], 75 * m[r][j + d]);
            }
            assert_ne!(26 * m[r][r], -75 * m[r][r + d]);
        }
        assert_eq!(i, b.len());
        assert_eq!(support[&w(&a)], d as i64);
        rates.insert(w(&a), d as i64);
    }
    assert_eq!(rates.len(), 12);
    let mut tiny = Ch::from([([0; 5], 1)]);
    for (&k, &d) in &support {
        if !rates.contains_key(&k) {
            tiny.insert(k, d);
        }
    }
    assert_eq!(tiny.len(), 3);
    println!("12 exact pencil ratios checked incl reversed-sign controls; remaining {tiny:?}");
    let mut cost = Ch::new();
    for l in include_str!("j26.log")
        .lines()
        .filter(|s| s.starts_with("special "))
    {
        let a = ints(l);
        let u = w(&a);
        let m = a[8];
        assert_eq!(a[5] - a[6] - a[7], m);
        assert_eq!(m, support[&u]);
        assert_eq!(a[9], m);
        assert_eq!(a[13], 0);
        if !tiny.contains_key(&u) {
            assert_eq!(&a[10..13], &[0, 0, 0]);
        }
        let mut b = Ch::from([(u, 1)]);
        if u[4] != 0 {
            let mut z = u;
            z[4] *= -1;
            b.insert(z, 1);
        }
        let c = coeff(&prod(&b, &f0), [2, 2, 0, 0, 0]);
        cost.insert(u, c);
    }
    for l in include_str!("j26plus.log")
        .lines()
        .filter(|s| s.starts_with("extra ["))
    {
        let a = ints(l);
        assert_eq!(a[6], support[&w(&a)]);
        assert_eq!(a[7], 0);
        assert_eq!(a[10], 0);
        count += 1;
    }
    assert_eq!(count, 14);
    assert_eq!(cost.len(), 14);
    assert_eq!(
        coeff(&prod(&Ch::from([([0; 5], 1)]), &f0), [2, 2, 0, 0, 0]),
        0
    );
    let mut total = 1;
    for (&u, &v) in &cost {
        if v != 0 {
            println!("adjoint {u:?} price {v} multiplicity {}", support[&u]);
        }
        total += v * support[&u];
    }
    assert_eq!(total, -1);
    println!("adjoint maximum including Tor {total}");
    for k in [[2, 0, 0, 0, 0], [4, 0, 0, 0, 0], [3, 3, 3, 3, 1]] {
        println!(
            "{k:?} tiny costs {:?}",
            tiny.keys()
                .map(|&u| coeff(&prod(&Ch::from([(u, 1)]), &f0), k))
                .collect::<Vec<_>>()
        );
    }
}
