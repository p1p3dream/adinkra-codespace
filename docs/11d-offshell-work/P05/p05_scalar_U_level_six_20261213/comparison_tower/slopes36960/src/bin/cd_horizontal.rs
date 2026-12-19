#[allow(dead_code)]
mod model {
    include!("../../../plane4224.rs");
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
    fn pencil(u: W, n: usize, expected: usize, rs: Vec<[Z; 2]>, cost: &mut usize) {
        let mut pure = vec![];
        let mut ranks = [0usize; 2];
        for a in 0..2 {
            let b = reduce(
                rs.iter()
                    .map(|pair| {
                        let mut r = pair[a].clone();
                        for (&i, v) in &pair[1 - a] {
                            r.insert(n + i, v.clone());
                        }
                        r
                    })
                    .collect(),
                cost,
            );
            ranks[a] = b.range(..n).count();
            for (_, r) in b.range(n..) {
                pure.push(r.iter().map(|(&i, v)| (i - n, v.clone())).collect());
            }
        }
        let b = reduce(pure, cost);
        let remain = null(&b, n);
        assert!(ranks.iter().all(|&r| r <= expected));
        assert!(b.len() <= expected);
        let gap = expected - b.len();
        println!(
            "type {u:?} CD {ranks:?} expected {expected} pure {} cost {cost} gap {gap}",
            b.len()
        );
        let mut x = vec![];
        for [a, c] in &rs {
            let mut r = Z::new();
            for (i, v) in remain.iter().enumerate() {
                for (l, s) in [a, c].iter().enumerate() {
                    let y = v
                        .iter()
                        .filter_map(|(j, f)| s.get(j).map(|a| a * f))
                        .sum::<I>();
                    if !y.is_zero() {
                        r.insert(2 * i + l, y);
                    }
                }
            }
            if !r.is_empty() {
                x.push(r);
            }
        }
        let b = reduce(x, cost);
        if gap == 0 {
            assert!(b.is_empty());
            return;
        }
        println!("residual {:?}", b);
    }
    pub fn check() {
        let (low, b, words) = basis();
        let ops = system(&low, &b, &words);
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
        println!("weights {}", tabs.len());
        let mut cost = 0;
        for (u, vs) in tabs {
            let name = format!("{u:?}");
            if !std::fs::read_to_string(std::env::args().nth(1).unwrap())
                .unwrap()
                .lines()
                .any(|v| v == name)
            {
                continue;
            }
            let st = std::fs::read_to_string("plane4224.log").unwrap();
            let expected = st
                .lines()
                .find_map(|l| l.strip_prefix(&name))
                .unwrap()
                .split_whitespace()
                .nth(3)
                .unwrap()
                .parse::<usize>()
                .unwrap();
            let n = vs.len();
            let mut eq = M::new();
            for (i, &(h, m)) in vs.iter().enumerate() {
                let z = mu[h];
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
            let mut rs = vec![];
            for [mut a, b] in rows.into_values() {
                for (&i, v) in &b {
                    *a.entry(i).or_default() += 8 * v;
                }
                rs.push([a, b]);
            }
            pencil(u, n, expected, rs, &mut cost);
        }
    }
}
fn main() {
    model::check()
}
