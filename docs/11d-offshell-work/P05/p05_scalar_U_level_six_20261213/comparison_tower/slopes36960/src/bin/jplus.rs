#[allow(dead_code)]
mod model {
    include!("../../../jlow_frame.rs");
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
    fn step(r: Z, j: usize, even: &[usize]) -> Z {
        let mut t = Z::new();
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
                *t.entry(k | (1 << (b / 2))).or_default() += &y * sign;
            }
        }
        t.retain(|_, v| !v.is_zero());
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
    fn extra(
        name: &str,
        depth: usize,
        low: &[Cov],
        b: &M<K, (Cov, R)>,
        w: &[Vec<usize>],
    ) -> Vec<[Stencil; 2]> {
        let mut seed = [Cov::new(), Cov::new()];
        for idx in 0..2 {
            for l in std::fs::read_to_string(format!("row{name}_{idx}.tsv"))
                .unwrap()
                .lines()
            {
                let a = l
                    .split_whitespace()
                    .map(|s| s.parse::<i64>().unwrap())
                    .collect::<Vec<_>>();
                let mut k: K = std::array::from_fn(|i| 31 - a[i] as u8);
                k[1..].sort();
                let u = k.iter().map(|&z| sg(z as usize & 21)).product::<i64>();
                add(&mut seed[idx], k, u * a[5]);
            }
        }
        let mut q = std::collections::VecDeque::from([(seed, 0usize)]);
        let mut full = M::new();
        let mut candidates = vec![];
        let mut pos = M::new();
        while let Some((t, k)) = q.pop_front() {
            if !insert(&mut full, t[0].clone(), M::new()) {
                continue;
            }
            for j in [0, 1, 2, 3, 5] {
                let d = k + usize::from(j == 3);
                if d <= depth {
                    q.push_back((t.each_ref().map(|v| lift(v, j, false)), d));
                }
            }
            for j in 0..5 {
                if k + usize::from(j >= 3) <= depth {
                    insert(&mut pos, bump(&t[0], j, false), R::new());
                }
            }
            candidates.push(t);
        }
        let mut ops = vec![];
        println!("output {} raises {}", full.len(), pos.len());
        for t in &candidates {
            if insert(&mut pos, t[0].clone(), R::new()) {
                let s = t.each_ref().map(|v| convert(v, low, b, w));
                println!("{} + {} terms", s[0].len(), s[1].len());
                ops.push(s);
            }
        }
        println!("extra {name} probes {}", ops.len());
        ops
    }
    pub fn check() {
        let (low, b, words) = basis();
        let mut ops = vec![];
        let mut group = vec![];
        for (name, depth, id) in [("4224", 1, 8), ("36960", 1, 10)] {
            let new = extra(name, depth, &low, &b, &words);
            group.extend(vec![id; new.len()]);
            ops.extend(new);
        }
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
        let mut count = if std::env::args().len() > 1 { 3 } else { 0 };
        let mut cost = if count == 3 { 43252 } else { 0 };
        let data = std::fs::read_to_string("jlow.log").unwrap();
        for (u, vs) in tabs {
            if count == 3 && std::env::args().len() > 1 && u <= [2, 2, 0, 0, 0] {
                continue;
            }
            let pattern = format!("deficits {u:?} ");
            let Some(meta) = data.lines().find_map(|s| s.strip_prefix(&pattern)) else {
                continue;
            };
            let gap = meta
                .split_once('[')
                .unwrap()
                .1
                .split(',')
                .next()
                .unwrap()
                .parse::<usize>()
                .unwrap();
            if gap == 0 {
                continue;
            }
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
            let mut gs = M::<(usize, usize), Z>::new();
            let key = format!("row {u:?} 1 ");
            let raw: Vec<Z> = data
                .lines()
                .filter_map(|s| s.strip_prefix(&key))
                .map(|s| {
                    s.trim_matches(['{', '}'])
                        .split(", ")
                        .map(|e| {
                            let (j, x) = e.split_once(": ").unwrap();
                            (j.parse().unwrap(), x.parse().unwrap())
                        })
                        .collect()
                })
                .collect();
            let base = reduce(raw, &mut cost);
            let cols = null(&base, n);
            let n = cols.len();
            let src: Vec<R> = ker0.iter().map(exact).collect();
            for (col, cc) in cols.iter().enumerate() {
                let mut v = Z::new();
                for (&i, x) in cc {
                    for (&k, y) in &src[i] {
                        *v.entry(k).or_default() += x * y;
                    }
                }
                let mut vs0 = vec![Z::new(); mu.len()];
                for (&i, x) in &v {
                    let (h, m) = vs[i];
                    vs0[h].insert(m, x.clone());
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
                    for (&m, x) in b {
                        for (k, y) in onj(h, m) {
                            *verify.entry(k).or_insert_with(I::zero) += x * y
                        }
                    }
                }
                assert!(verify.values().all(|x| x.is_zero()));
                let mut cache = M::new();
                for h in 0..4 {
                    for (&m, x) in &vs0[h] {
                        for r in 0..2 {
                            if let Some((a, b)) = act(m, 16 * r) {
                                *gs.entry((h + r, a)).or_default().entry(col).or_default() += x * b;
                            }
                        }
                    }
                }
                for (l, op) in ops.iter().enumerate() {
                    for (idx, st) in op.iter().enumerate() {
                        if group[l] < 8 && idx == 1 {
                            continue;
                        }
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
                            for (&m, y) in w.iter() {
                                if let Some((m, f)) = act(m, b) {
                                    if let Some((m, g)) = act(m, a) {
                                        *rows.entry((l, m)).or_default()[idx]
                                            .entry(col)
                                            .or_default() += c * (y * f * g);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            let g = reduce(gs.into_values().collect(), &mut cost);
            assert_eq!(g.len(), gap);
            let mut b = vec![];
            let mut d = vec![];
            for ((l, _), [mut x, y]) in rows {
                if group[l] == 10 {
                    for t in x.values_mut() {
                        *t *= 5;
                    }
                    for (k, v) in y {
                        *x.entry(k).or_default() += v;
                    }
                    b.push(x);
                } else {
                    for (k, v) in &y {
                        *x.entry(*k).or_default() += v * 8;
                    }
                    d.push([x, y]);
                }
            }
            let t = reduce(b, &mut cost);
            let pure = reduce(constraints(n, &d, 0, &mut cost), &mut cost);
            let def = |a: &Basis, c: &mut usize| {
                reduce(a.values().chain(g.values()).cloned().collect(), c).len() - a.len()
            };
            println!(
                "extra {u:?} n {n} G {gap} B {} pureD {} gaps {} {} cost {cost}",
                t.len(),
                pure.len(),
                def(&t, &mut cost),
                def(&pure, &mut cost)
            );
            for (i, row) in g.values().enumerate() {
                println!("g {u:?} {i} {row:?}");
            }
            for [mut x, mut y] in d {
                x.retain(|_, v| !v.is_zero());
                y.retain(|_, v| !v.is_zero());
                if !x.is_empty() || !y.is_empty() {
                    println!("d {u:?} {x:?} {y:?}");
                }
            }
        }
        assert_eq!(count, 12);
    }
}
fn main() {
    model::check()
}
