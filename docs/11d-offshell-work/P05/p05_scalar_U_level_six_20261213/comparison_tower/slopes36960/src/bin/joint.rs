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
    fn second(low: &[Cov], b: &M<K, (Cov, R)>, w: &[Vec<usize>]) -> Vec<[Stencil; 2]> {
        let mut seed = [Cov::new(), Cov::new()];
        for idx in 0..2 {
            for l in std::fs::read_to_string(format!("row4224_{idx}.tsv"))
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
                if d == 0 {
                    q.push_back((t.each_ref().map(|v| lift(v, j, false)), d));
                }
            }
            for j in 0..5 {
                if k + usize::from(j >= 3) == 0 {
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
        assert_eq!((full.len(), ops.len()), (4, 4));
        ops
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
    fn pencil(u: W, n: usize, goal: usize, rows: M<(usize, usize), [Z; 2]>, cost: &mut usize) {
        let mut p = vec![];
        let mut q = vec![];
        let mut b = M::<usize, R>::new();
        for ((l, _), [mut a, mut d]) in rows {
            for (&i, v) in &d {
                *a.entry(i).or_default() += v * (if l < 8 { -1i32 } else { 8i32 });
            }
            a.retain(|_, v| !v.is_zero());
            d.retain(|_, v| !v.is_zero());
            for r in [&a, &d] {
                if b.len() == goal {
                    break;
                }
                use num_traits::ToPrimitive;
                let mut z = R::new();
                for (&i, v) in r {
                    inc(&mut z, i, (v % P).to_i64().unwrap())
                }
                while let Some((&j, &x)) = z.first_key_value() {
                    if let Some(t) = b.get(&j) {
                        *cost += t.len();
                        assert!(*cost < 15000000);
                        for (&i, &y) in t {
                            inc(&mut z, i, -x * y)
                        }
                    } else {
                        let inv = power(x, P - 2);
                        for y in z.values_mut() {
                            *y = *y * inv % P;
                        }
                        b.insert(j, z);
                        break;
                    }
                }
            }
            if !(a.is_empty() && d.is_empty()) {
                if l < 8 {
                    p.push([a, d]);
                } else {
                    q.push([a, d]);
                }
            }
        }
        assert_eq!(b.len(), goal);
        for z in p.iter_mut().chain(&mut q).flatten() {
            *z = b
                .keys()
                .enumerate()
                .filter_map(|(j, k)| z.get(k).map(|x| (j, x.clone())))
                .collect();
        }
        let mut c = constraints(goal, &p, 0, cost);
        c.extend(constraints(goal, &p, 1, cost));
        let mut base = reduce(c, cost);
        let mut h = null(&base, goal);
        let first = h.len();
        if first > 0 {
            let src = q
                .iter()
                .map(|s| {
                    s.each_ref().map(|r| {
                        h.iter()
                            .enumerate()
                            .filter_map(|(i, v)| {
                                let a = v
                                    .iter()
                                    .filter_map(|(j, z)| r.get(j).map(|y| z * y))
                                    .sum::<I>();
                                if a.is_zero() {
                                    None
                                } else {
                                    Some((i, a))
                                }
                            })
                            .collect::<Z>()
                    })
                })
                .collect::<Vec<_>>();
            let reduced = reduce(constraints(first, &src, 0, cost), cost);
            if reduced.len() < first {
                let extra = null(&reduced, first);
                let mut small = vec![];
                for w in &extra {
                    let mut v = Z::new();
                    for (i, x) in w {
                        for (&j, y) in &h[*i] {
                            *v.entry(j).or_default() += x * y;
                        }
                    }
                    primitive(&mut v);
                    small.push(v);
                }
                h = small;
                for (name, r) in [("P", &p), ("Q", &q)] {
                    let mut bank = vec![];
                    for pair in r {
                        let mut t = Z::new();
                        for (i, v) in h.iter().enumerate() {
                            for (k, s) in pair.iter().enumerate() {
                                let a = v
                                    .iter()
                                    .filter_map(|(j, z)| s.get(j).map(|y| z * y))
                                    .sum::<I>();
                                if !a.is_zero() {
                                    t.insert(2 * i + k, a);
                                }
                            }
                        }
                        if !t.is_empty() {
                            bank.push(t);
                        }
                    }
                    base = reduce(bank, cost);
                    println!("res {u:?} {name} dim {} {:?}", h.len(), base);
                }
            } else {
                h.clear();
            }
        }
        println!(
            "{u:?} raw {n} target {goal} pure-first {first} remaining {} charge {cost}",
            h.len()
        );
    }
    pub fn check() {
        let (low, b, words) = basis();
        let mut ops = system(&low, &b, &words);
        ops.extend(second(&low, &b, &words));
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
            if u[0] % 2 != std::env::args().nth(1).unwrap().parse().unwrap() {
                continue;
            }
            let st = std::fs::read_to_string("both-rest.log").unwrap()
                + &std::fs::read_to_string("both-narrow.log").unwrap();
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
            pencil(u, n, expected, rows, &mut cost);
        }
    }
}
fn main() {
    model::check()
}
