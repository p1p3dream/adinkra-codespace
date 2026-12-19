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
        let mut tests = vec![];
        for w in total.keys() {
            let row = cols
                .iter()
                .map(|(_, _, m)| *m.get(w).unwrap_or(&0))
                .collect::<Vec<_>>();
            if row.iter().any(|n| *n < 0) {
                tests.push((*w, row));
            }
        }
        // Verify keys that cancel completely on the full space are included too.
        for (_, _, m) in &cols {
            for w in m.keys() {
                if !total.contains_key(w) && !tests.iter().any(|(t, _)| t == w) {
                    tests.push((
                        *w,
                        cols.iter()
                            .map(|(_, _, c)| *c.get(w).unwrap_or(&0))
                            .collect(),
                    ));
                }
            }
        }
        let mut tree = vec![(vec![0i64; tests.len()], 0i64, vec![0i64; 15])];
        for j in (0..15).rev() {
            let mut next = vec![];
            for (p, z, v) in tree {
                for n in 0..=cols[j].1 {
                    let q = p
                        .iter()
                        .zip(&tests)
                        .map(|(m, (_, t))| m + t[j] * n)
                        .collect::<Vec<_>>();
                    if q.iter().zip(&tests).all(|(m, (_, t))| {
                        m + (0..j).map(|i| t[i].max(0) * cols[i].1).sum::<i64>() >= 0
                    }) {
                        let w = cols[j].0;
                        let mut x = v.clone();
                        x[j] = n;
                        next.push((q, z + n * dim(w) * if w[4] == 0 { 1 } else { 2 }, x));
                    }
                }
            }
            tree = next;
        }
        let mut list = vec![];
        let labels = include_str!("../mixed/sieve.log")
            .lines()
            .filter(|l| l.starts_with("weights"))
            .map(vector)
            .collect::<Vec<_>>();
        let mut best = (i64::MAX, 0);
        for (q, size, v) in tree {
            if size == 0 || size == 65536 {
                continue;
            }
            let idx = labels
                .iter()
                .map(|w| v[cols.iter().position(|x| x.0 == *w).unwrap()])
                .collect::<Vec<_>>();
            let excess = q
                .iter()
                .zip(&tests)
                .map(|(m, (w, _))| {
                    let diff = (*m - total.get(w).copied().unwrap_or(0)).max(0);
                    let mut d = 1i128;
                    let mut denom = 1i128;
                    for i in 0..5 {
                        let r = 9 - 2 * i as i128;
                        let u = w[i] as i128 + r;
                        d *= u;
                        denom *= r;
                        for j in 0..i {
                            let e = 9 - 2 * j as i128;
                            let x = w[j] as i128 + e;
                            d *= x * x - u * u;
                            denom *= e * e - r * r;
                        }
                    }
                    assert_eq!(d % denom, 0);
                    diff * (d / denom) as i64
                })
                .sum::<i64>();
            assert!(excess >= 5940);
            best = best.min((excess, size));
            list.push((size, idx, excess));
        }
        list.sort();
        let a = list
            .iter()
            .map(|(z, x, _)| format!("pass {z} {x:?}"))
            .collect::<Vec<_>>();
        assert_eq!(
            a,
            include_str!("one_side.log")
                .lines()
                .filter(|l| l.starts_with("pass"))
                .collect::<Vec<_>>()
        );
        println!("all {} one-sided proper lifts agree, cheapest right {:?}, minimum (lost input dimensions, right size) {:?}",list.len(),list[0],best);
        println!(
            "necessary generic rank of a nonzero free proper constrained scalar >= {}",
            65536 * list[0].0
        );
    }
}
fn main() {
    audit::run()
}
