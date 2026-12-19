// Independent control: D5 tensor via shifted orbit signs, triangular branching,
// and direct testing of the published 27 inequalities. No enumeration of operators.
#[allow(dead_code)]
mod audit {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/audit.rs");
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
    fn witness(w: W) -> i64 {
        let mut z = C::new();
        // For every possible correction mu to lambda=w, build the actual
        // two-sign branching character and invert it by subtraction.
        for a in 0i32..32 {
            let mut u = plus(w, std::array::from_fn(|j| 2 * ((a >> j) & 1)));
            if !u.windows(2).all(|p| p[0] >= p[1]) {
                continue;
            }
            let mut c = C::new();
            put(&mut c, u, 1);
            if u[4] != 0 {
                u[4] *= -1;
                put(&mut c, u, 1)
            }
            let weight = dim(u) * c.len() as i64;
            let coeff = *lift(c).get(&w).unwrap_or(&0);
            assert_eq!(coeff, if a.count_ones() % 2 == 0 { 1 } else { -1 });
            z.insert(u, weight);
        }
        *z.values().min().unwrap()
    }
    fn vector(line: &str) -> W {
        line.split('[')
            .nth(1)
            .unwrap()
            .split(']')
            .next()
            .unwrap()
            .split(", ")
            .map(|a| a.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap()
    }
    pub fn run() {
        let mut s = C::new();
        put(&mut s, [0; 5], 1);
        for b in (0u32..32).filter(|x| x.count_ones() % 2 == 1) {
            let v = std::array::from_fn(|i| 2 * ((b >> i) & 1) as i32 - 1);
            for (u, n) in s.clone() {
                put(&mut s, plus(u, v), n)
            }
        }
        // Recover multiplicities without reading layers or using the short-root denominator.
        let mut terms = C::new();
        for (&v, &n) in &s {
            if let Some((u, k)) = d_highest(plus(v, [8, 6, 4, 2, 0])) {
                put(&mut terms, u, n * k)
            }
        }
        terms.retain(|_, m| *m != 0);
        assert_eq!(terms.iter().map(|(&v, &n)| n * dim(v)).sum::<i64>(), 65536);
        let mut cols = vec![];
        let mut total = C::new();
        for (&w, &n) in terms.iter().filter(|(u, _)| u[4] >= 0) {
            let mut c = product(&s, w);
            let mut u = w;
            u[4] *= -1;
            assert_eq!(terms[&u], n);
            if w != u {
                for (a, b) in product(&s, u) {
                    put(&mut c, a, b);
                }
            }
            let col = lift(c);
            for (&v, &m) in &col {
                put(&mut total, v, n * m)
            }
            cols.push((w, n, col));
        }
        assert_eq!(cols.len(), 15);
        assert!(total.values().all(|&m| m >= 0));
        assert_eq!(total[&[4, 0, 0, 0, 0]], 1);
        // Test the functional without taking the box bound on any multiplicity.
        let mut f = C::new();
        for l in include_str!("functional.txt").lines() {
            let r: Vec<i64> = l.split_whitespace().map(|s| s.parse().unwrap()).collect();
            assert_eq!(r.len(), 7);
            let w: W = std::array::from_fn(|j| r[j + 1].try_into().unwrap());
            assert!(f.insert(w, r[0]).is_none());
            assert_eq!(total.get(&w).copied().unwrap_or_default(), r[6]);
            assert!(r[6] == 0 || w[0] >= 13 || w == [12, 2, 2, 2, 0]);
        }
        let dot = |c: &C, g: &C| {
            g.iter()
                .map(|(w, p)| p * c.get(w).copied().unwrap_or(0))
                .sum::<i64>()
        };
        assert_eq!(f.len(), 14);
        for (w, _, c) in &cols {
            let value = dot(c, &f);
            println!("{w:?} -> {value}");
            assert_eq!(value, 0);
        }
        let tor = C::from([([0; 5], 1), ([1; 5], 1), ([2, 2, 0, 0, 0], 1)]);
        assert_eq!(dot(&tor, &f), -1);
        assert_eq!(dot(&total, &f), 0);
        for &w in f.keys() {
            for y in [0, -1] {
                let mut g = f.clone();
                *g.get_mut(&w).unwrap() *= y;
                assert!(cols.iter().any(|(_, _, c)| dot(c, &g) != 0));
            }
        }
        let mut changed = tor.clone();
        changed.remove(&[2, 2, 0, 0, 0]);
        assert_eq!(dot(&changed, &f), 0);
        println!("verified 14 parent coefficients, 15 package identities, 28 mutations; signed Tor value -1, without 55 zero");
        // Independent enumeration of proper single-scalar inventories with ordinary Tor,
        // using inequalities with partial-sum pruning.
        let mut labels = include_str!("../mixed/sieve.log")
            .lines()
            .filter(|l| l.starts_with("weights"))
            .map(vector)
            .collect::<Vec<_>>();
        assert_eq!(labels.len(), 15);
        let mut keys = std::collections::BTreeSet::new();
        for (_, _, c) in &cols {
            keys.extend(c.keys().copied());
        }
        keys.extend(tor.keys().copied());
        let need = [
            [0; 5],
            [1; 5],
            [4, 0, 0, 0, 0],
            [2, 2, 2, 0, 0],
            [3, 1, 1, 1, 1],
        ];
        for w in need {
            assert!(keys.contains(&w));
        }
        let keys = keys.into_iter().collect::<Vec<_>>();
        let mut tree = vec![(
            keys.iter()
                .map(|w| tor.get(w).copied().unwrap_or(0))
                .collect::<Vec<_>>(),
            0i64,
            0i64,
        )];
        labels.reverse();
        for (j, &x) in labels.iter().enumerate() {
            let (_, m, c) = cols.iter().find(|a| a.0 == x).unwrap();
            let ceiling = keys
                .iter()
                .map(|w| {
                    cols.iter()
                        .filter(|(x, _, _)| labels[j + 1..].contains(x))
                        .map(|(_, n, z)| n * z.get(w).copied().unwrap_or(0).max(0))
                        .sum::<i64>()
                })
                .collect::<Vec<_>>();
            let mut next = vec![];
            for (q, size, id) in &tree {
                for n in 0..=*m {
                    let z = q
                        .iter()
                        .zip(&keys)
                        .map(|(x, w)| x + n * c.get(w).copied().unwrap_or(0))
                        .collect::<Vec<_>>();
                    if z.iter().zip(&ceiling).all(|(a, b)| a + b >= 0) {
                        next.push((
                            z,
                            size + n * dim(x) * if x[4] == 0 { 1 } else { 2 },
                            id * (m + 1) + n,
                        ));
                    }
                }
            }
            tree = next;
        }
        let dim_b = |w: W| {
            let r = [9, 7, 5, 3, 1];
            let v = plus(w, r);
            let scale = |a: W| {
                let mut n = 1i128;
                for i in 0..5 {
                    n *= a[i] as i128;
                    for j in i + 1..5 {
                        n *= (a[i] * a[i] - a[j] * a[j]) as i128;
                    }
                }
                n
            };
            let (n, d) = (scale(v), scale(r));
            assert_eq!(n % d, 0);
            (n / d) as i64
        };
        let mut pass = vec![];
        let mut count = 0;
        for (q, size, id) in tree {
            if size == 0 || size == 65536 {
                continue;
            }
            count += 1;
            let mut gap = 0;
            let mut outside = 0;
            for (&m, &w) in q.iter().zip(&keys) {
                let n = total.get(&w).copied().unwrap_or(0);
                if m > n {
                    let d = dim_b(w);
                    gap += (m - n) * d;
                    if n == 0 {
                        outside += m * d;
                    }
                }
            }
            assert!(outside >= 429 && gap >= 24136);
            if q.iter()
                .zip(&keys)
                .any(|(&n, w)| n == 0 && need.contains(w))
            {
                continue;
            }
            pass.push(format!("pass {id} {size} {gap} {outside} -1"));
        }
        pass.sort();
        let mut original = include_str!("ordinary.log")
            .lines()
            .filter(|l| l.starts_with("pass "))
            .collect::<Vec<_>>();
        original.sort();
        assert_eq!((count, pass.len()), (952, 651));
        assert_eq!(pass, original);
        println!("single inventory: {count} nonnegative; all {} origin-sufficient character records agree",pass.len());
    }
}
fn main() {
    audit::run()
}
