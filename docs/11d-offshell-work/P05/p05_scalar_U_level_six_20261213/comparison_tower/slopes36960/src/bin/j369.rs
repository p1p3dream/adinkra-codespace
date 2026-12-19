#[allow(dead_code)]
mod model {
    include!("../../../plane36960.rs");
    fn rat(x: i64) -> (i64, i64) {
        let (mut a, mut b, mut c, mut d) = (P, x.rem_euclid(P), 0, 1);
        while b > 32767 {
            let q = a / b;
            (a, b) = (b, a - q * b);
            (c, d) = (d, c - q * d);
        }
        assert!(d.abs() <= 32768 && (x * d - b) % P == 0);
        (b * d.signum(), d.abs())
    }
    fn gcd(a: i64, b: i64) -> i64 {
        if b == 0 {
            a.abs()
        } else {
            gcd(b, a % b)
        }
    }
    fn exact(x: &R) -> R {
        let z = x.values().fold(1, |d, &x| {
            let q = rat(x).1;
            d / gcd(d, q) * q
        });
        x.iter()
            .map(|(&i, &v)| {
                let (a, b) = rat(v);
                (i, a * (z / b))
            })
            .collect()
    }
    fn step(r: R, j: usize, even: &[usize]) -> R {
        let mut t = R::new();
        for (m, y) in r {
            for &a in even {
                if m >> (a / 2) & 1 == 0 {
                    continue;
                }
                let b = match j {
                    4 if a & 24 == 0 => a + 24,
                    0..=3 if a >> j & 3 == 2 => a ^ (3 << j),
                    _ => continue,
                };
                if m >> (b / 2) & 1 == 1 {
                    continue;
                }
                let k = m ^ (1 << (a / 2));
                let sign = sg((m & ((1 << (a / 2)) - 1)) ^ (k & ((1 << (b / 2)) - 1)));
                *t.entry(k | (1 << (b / 2))).or_default() += y * sign;
            }
        }
        t.retain(|_, v| *v != 0);
        t
    }
    use num_bigint::BigInt as I;
    use num_integer::Integer;
    use num_traits::{One, Zero};
    type Z = M<usize, I>;
    type Basis = M<usize, Z>;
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
    fn null(b: &Basis, n: usize) -> Vec<Z> {
        let mut ans = vec![];
        for i in 0..n {
            if b.contains_key(&i) {
                continue;
            }
            let mut v = Z::from([(i, I::one())]);
            for (&j, r) in b.iter().rev() {
                let x = r
                    .iter()
                    .filter_map(|(k, y)| v.get(k).map(|a| a * y))
                    .sum::<I>();
                if x.is_zero() {
                    continue;
                }
                let g = x.gcd(&r[&j]);
                let a = &r[&j] / &g;
                for w in v.values_mut() {
                    *w *= &a;
                }
                v.insert(j, -x / g);
                primitive(&mut v);
            }
            ans.push(v);
        }
        ans
    }
    fn constraints(n: usize, rs: &[[Z; 2]], a: usize, cost: &mut usize) -> Vec<Z> {
        let b = reduce(
            rs.iter()
                .map(|p| {
                    let mut r = p[a].clone();
                    for (&i, x) in &p[1 - a] {
                        r.insert(i + n, x.clone());
                    }
                    r
                })
                .collect(),
            cost,
        );
        b.range(n..)
            .map(|(_, r)| r.iter().map(|(&i, x)| (i - n, x.clone())).collect())
            .collect()
    }
    // A pure, B second anchor; necessary rows of B+sA.
    fn pencil(u: W, n: usize, extra: usize, rows: M<(usize, usize), [Z; 2]>, cost: &mut usize) {
        let mut p = vec![];
        for (_, [mut a, mut b]) in rows {
            for (&k, y) in &b {
                *a.entry(k).or_default() -= y
            }
            a.retain(|_, v| !v.is_zero());
            b.retain(|_, v| !v.is_zero());
            if !(a.is_empty() && b.is_empty()) {
                p.push([a, b]);
            }
        }
        let ar = reduce(p.iter().map(|r| r[0].clone()).collect(), cost).len();
        assert_eq!(ar, extra);
        let joint = reduce(p.iter().flatten().cloned().collect(), cost).len();
        let br = reduce(p.iter().map(|r| r[1].clone()).collect(), cost).len();
        let pureb = reduce(constraints(n, &p, 0, cost), cost);
        let purea = reduce(constraints(n, &p, 1, cost), cost);
        let both = reduce(
            purea.values().chain(pureb.values()).cloned().collect(),
            cost,
        )
        .len();
        let width = joint - pureb.len();
        println!("J {u:?} n {n} A {ar} B {br} AB {joint} pureB {} purepair {both} residue {} {} cost {cost}",pureb.len(),width,joint-both);
        if width > 0 {
            let v = null(&pureb, n);
            let project = |r: &Z| -> Z {
                v.iter()
                    .enumerate()
                    .filter_map(|(i, x)| {
                        let y: I = r.iter().filter_map(|(k, b)| x.get(k).map(|a| a * b)).sum();
                        (!y.is_zero()).then_some((i, y))
                    })
                    .collect()
            };
            let basis = reduce(p.iter().map(|r| project(&r[0])).collect(), cost);
            assert_eq!(basis.len(), width);
            let mut pat = std::collections::BTreeSet::new();
            for [a, b] in &p {
                let mut z = Z::new();
                for (i, j) in basis.keys().enumerate() {
                    for (r, row) in [a, b].iter().enumerate() {
                        let y: I = row
                            .iter()
                            .filter_map(|(k, b)| v[*j].get(k).map(|a| a * b))
                            .sum();
                        z.insert(2 * i + r, y);
                    }
                }
                primitive(&mut z);
                if z.first_key_value().is_some_and(|(_, n)| n < &I::zero()) {
                    for x in z.values_mut() {
                        *x *= -1
                    }
                }
                if !z.is_empty() {
                    pat.insert(z);
                }
            }
            println!("patterns {pat:?}");
        }
    }
    fn onj(h: usize, m: usize) -> Vec<((usize, usize, usize), i64)> {
        let mut terms = vec![];
        if h >= 4 {
            return terms;
        }
        for b in 0..2 {
            if let Some((n, y)) = act(m, 16 * b) {
                for j in 0..10 {
                    let (a, d) = if j < 2 {
                        (16 * j, 0)
                    } else {
                        ((1 << ((j - 2) / 2)) + 16 * (j % 2), j % 2)
                    };
                    if let Some((k, s)) = act(n, a) {
                        terms.push((
                            (if j < 2 { 5 + j } else { 7 + (j - 2) / 2 }, h + b + d, k),
                            y * s,
                        ))
                    }
                }
            }
        }
        terms
    }
    pub fn check() {
        let (low, b, words) = basis();
        let mut ops = system(&low, &b, &words);
        let mu = low
            .iter()
            .map(|s| wt(*s.keys().next().unwrap()))
            .collect::<Vec<_>>();
        let even = (0usize..32)
            .filter(|x| x.count_ones() % 2 == 0)
            .collect::<Vec<_>>();
        let mut tabs = M::<W, Vec<(usize, usize)>>::new();
        for m in 0..65536usize {
            let w: W = std::array::from_fn(|i| {
                even.iter()
                    .filter(|&&k| m >> (k / 2) & 1 == 1)
                    .map(|a| if a >> i & 1 == 1 { 1 } else { -1 })
                    .sum()
            });
            for (h, q) in mu.iter().enumerate() {
                let u = std::array::from_fn(|i| w[i] - q[i]);
                if dom(u) && u[4] >= 0 {
                    tabs.entry(u).or_default().push((h, m));
                }
            }
        }
        for h in 0..4 {
            let mut k = [0u8; 5];
            for i in 5 - h..5 {
                k[i] = 16
            }
            assert_eq!(low[h], Cov::from([(k, 120)]));
        }
        let mut count = 0;
        let mut cost = 0;
        for (u, vs) in tabs {
            let p = format!("{u:?} dim=");
            let Some(line) = include_str!("../../../pencil_exact.log")
                .lines()
                .find(|s| s.starts_with(&p))
            else {
                continue;
            };
            let extra = line
                .split_once("mult=")
                .unwrap()
                .1
                .parse::<usize>()
                .unwrap();
            let z: Vec<_> = include_str!("../../../g_char.txt")
                .lines()
                .map(|line| {
                    line.split_whitespace()
                        .map(|y| y.parse::<i64>().unwrap())
                        .collect::<Vec<_>>()
                })
                .find(|v| v[..5] == u)
                .unwrap();
            let expected = (z[7] - z[8]) as usize + extra;
            count += if u[4] == 0 { 1 } else { 2 };
            let n = vs.len();
            let mut eq = M::new();
            for (i, &(h, m)) in vs.iter().enumerate() {
                let z = mu[h];
                for (k, y) in onj(h, m) {
                    inc(eq.entry(k).or_default(), i, y);
                }
                for j in 0..5 {
                    let mut r = R::from([(m, 1)]);
                    let k = if j == 4 {
                        -z[3] - z[4]
                    } else {
                        z[j + 1] - z[j]
                    };
                    assert!(k >= 0 && k % 2 == 0);
                    for _ in 0..=k / 2 {
                        r = raise(r, j, &even)
                    }
                    for (t, y) in r {
                        inc(eq.entry((j, h, t)).or_default(), i, y)
                    }
                }
            }
            let ker0 = ker(eq, n, &mut cost);
            let n = ker0.len();
            assert_eq!(n, expected, "{u:?}");
            if n == 0 {
                continue;
            }
            let mut rows = M::<(usize, usize), [Z; 2]>::new();
            for (col, t) in ker0.iter().enumerate() {
                let v = exact(t);
                let mut vs0 = vec![R::new(); mu.len()];
                for (&i, &x) in &v {
                    let (h, m) = vs[i];
                    vs0[h].insert(m, x);
                }
                for (h, &z) in mu.iter().enumerate() {
                    for j in 0..5 {
                        let mut x = vs0[h].clone();
                        for _ in 0..=if j == 4 {
                            (-z[3] - z[4]) / 2
                        } else {
                            (z[j + 1] - z[j]) / 2
                        } {
                            x = step(x, j, &even);
                        }
                        assert!(x.is_empty());
                    }
                }
                let mut verify = M::new();
                for (h, b) in vs0.iter().enumerate() {
                    for (&m, &x) in b {
                        for (k, y) in onj(h, m) {
                            *verify.entry(k).or_insert(0i128) += (x * y) as i128
                        }
                    }
                }
                assert!(verify.values().all(|&x| x == 0));
                let mut cache = M::new();
                for (l, op) in ops.iter().enumerate() {
                    for (idx, st) in op.iter().enumerate() {
                        for (&(a, b, i), &coef) in st {
                            let (num, d) = rat(coef);
                            assert_eq!(116121600 % d, 0);
                            let c = (num as i128) * (116121600 / d) as i128;
                            let w = cache.entry(i).or_insert_with(|| {
                                let w = &words[i];
                                let mut x = vs0[w[0]].clone();
                                for &j in &w[1..] {
                                    x = step(x, j, &even)
                                }
                                x
                            });
                            for (&m, &y) in w.iter() {
                                if let Some((m, f)) = act(m, b) {
                                    if let Some((m, g)) = act(m, a) {
                                        *rows.entry((l, m)).or_default()[idx]
                                            .entry(col)
                                            .or_default() += c * (y * f * g) as i128;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            pencil(u, n, extra, rows, &mut cost);
        }
        assert_eq!(count, 29);
    }
}
fn main() {
    model::check()
}
