#[allow(dead_code)]
mod model {
    include!("plane36960.rs");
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
    fn span() {
        let mut seed = Cov::new();
        for l in std::fs::read_to_string("row36960_0.tsv").unwrap().lines() {
            let a = l
                .split_whitespace()
                .map(|s| s.parse::<i64>().unwrap())
                .collect::<Vec<_>>();
            let mut k: K = std::array::from_fn(|i| 31 - a[i] as u8);
            k[1..].sort();
            add(
                &mut seed,
                k,
                k.iter().map(|&z| sg(z as usize & 21)).product::<i64>() * a[5],
            );
        }
        let mut q = std::collections::VecDeque::from([(seed, 0usize)]);
        let mut full = M::new();
        let mut r = vec![];
        while let Some((t, k)) = q.pop_front() {
            if !insert(&mut full, t.clone(), R::new()) {
                continue;
            }
            for j in [0, 1, 2, 3, 5] {
                let d = k + usize::from(j == 3);
                if d <= 1 {
                    q.push_back((lift(&t, j, false), d));
                }
            }
            r.push(t.into_iter().collect::<Vec<_>>());
        }
        super::span::check(&r);
    }
    fn test(
        v: &R,
        vs: &[(usize, usize)],
        mu: &[W],
        even: &[usize],
        words: &[Vec<usize>],
        ops: &[[Stencil; 2]],
    ) -> (usize, usize) {
        let mut vs0 = vec![R::new(); mu.len()];
        for (&i, &x) in v {
            let (h, m) = vs[i];
            vs0[h].insert(m, x);
        }
        for (h, &u) in mu.iter().enumerate() {
            for j in 0..5 {
                let mut x = vs0[h].clone();
                for _ in 0..=if j == 4 {
                    (-u[3] - u[4]) / 2
                } else {
                    (u[j + 1] - u[j]) / 2
                } {
                    x = step(x, j, even);
                }
                assert!(x.is_empty());
            }
        }
        let mut cache = M::new();
        let mut count = 0;
        let mut rejected = 0;
        for st in ops.iter().flatten() {
            let mut dot = M::<usize, i128>::new();
            let mut flipped = M::<usize, i128>::new();
            for (&(a, b, i), &coef) in st {
                let (n, d) = rat(coef);
                assert_eq!(116121600 % d, 0);
                let c = (n as i128) * (116121600 / d) as i128;
                let w = cache.entry(i).or_insert_with(|| {
                    let w = &words[i];
                    let mut x = vs0[w[0]].clone();
                    for &j in &w[1..] {
                        x = step(x, j, even)
                    }
                    x
                });
                for (&m, &y) in w.iter() {
                    if let Some((m, f)) = act(m, b) {
                        if let Some((m, g)) = act(m, a) {
                            *dot.entry(m).or_default() += c * (y * f * g) as i128;
                            *flipped.entry(m).or_default() +=
                                if a > b { -c } else { c } * (y * f * g) as i128;
                            count += 1;
                        }
                    }
                }
            }
            assert!(dot.values().all(|&v| v == 0));
            if flipped.values().any(|&z| z != 0) {
                rejected += 1;
            }
        }
        (count, rejected)
    }
    pub fn lower() {
        span();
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
            if ![[8, 2, 2, 0, 0], [9, 3, 1, 1, 1]].contains(&u) {
                continue;
            }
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
            let mut rows = M::<(usize, usize), [R; 2]>::new();
            for (col, t) in ker0.iter().enumerate() {
                let mut vs0 = vec![R::new(); low.len()];
                for (&i, &k) in t {
                    let (h, m) = vs[i];
                    vs0[h].insert(m, k);
                }
                let mut cache = M::new();
                for (l, op) in ops.iter().enumerate() {
                    for (idx, stencil) in op.iter().enumerate() {
                        for (&(a, b, j), &c) in stencil {
                            let vector = cache.entry(j).or_insert_with(|| {
                                let word = &words[j];
                                let mut y = vs0[word[0]].clone();
                                for &r in &word[1..] {
                                    y = raise(y, r, &even);
                                }
                                y
                            });
                            for (&m, &y) in vector.iter() {
                                if let Some((b0, f)) = act(m, b) {
                                    if let Some((h, g)) = act(b0, a) {
                                        inc(
                                            &mut rows.entry((l, h)).or_default()[idx],
                                            col,
                                            c * f * g * y,
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            }
            let mut stack = M::new();
            for ((l, k), [a, b]) in rows {
                stack.insert((l, k, 0), a);
                stack.insert((l, k, 1), b);
            }
            let lost = ker(stack, n, &mut cost);
            let mut visits = 0;
            let mut bad = 0;
            for w in &lost {
                let mut r = R::new();
                for (&h, &x) in w {
                    for (&i, &y) in &ker0[h] {
                        inc(&mut r, i, x * y);
                    }
                }
                let v = exact(&r);
                let (terms, fail) = test(&v, &vs, &mu, &even, &words, &ops);
                visits += terms;
                bad += fail;
            }
            assert!(bad > 0);
            assert_eq!((n, lost.len()), if u[0] == 8 { (40, 23) } else { (19, 8) });
            println!("weight {u:?} raw {n} independent {} exact products {visits} failed sign checks {bad} cumulative {cost}",lost.len());
        }
    }
}
fn main() {
    model::lower()
}
#[allow(dead_code)]
mod span {
    include!("top36960.rs");
    pub fn check(rows: &[Vec<([u8; 5], i64)>]) {
        let v = rows
            .iter()
            .map(|r| r.iter().map(|&(k, x)| (k, x as i128)).collect::<F>())
            .collect::<Vec<_>>();
        let mut b = Map::new();
        for r in &v {
            assert!(pivot(&mut b, r.clone()));
        }
        assert_eq!(b.len(), 118);
        for r in &v {
            for j in 0..5 {
                let mut out = F::new();
                for (&k, &z) in r {
                    for t in 0..5 {
                        if t > 1 && k[t] == k[t - 1] {
                            continue;
                        }
                        let mut a = k;
                        if j == 4 {
                            if a[t] & 16 != 0 {
                                continue;
                            }
                            a[t] |= 16;
                        } else {
                            if (a[t] >> j) & 3 != 2 {
                                continue;
                            }
                            a[t] ^= 3 << j;
                        }
                        if a.iter().map(|x| (x & 15).count_ones()).sum::<u32>() > 4 {
                            continue;
                        }
                        let n = if t == 0 {
                            1
                        } else {
                            a[1..].iter().filter(|&&x| x == a[t]).count() as i128
                        };
                        a[1..].sort();
                        put(&mut out, a, n * z);
                    }
                }
                assert!(!pivot(&mut b, out));
            }
        }
        println!(
            "exact B5 truncated span {} checked {} raises",
            v.len(),
            5 * v.len()
        );
    }
}
