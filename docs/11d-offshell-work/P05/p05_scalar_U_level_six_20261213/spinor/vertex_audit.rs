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
        let mut checks = vec![];
        for line in include_str!("budget.log")
            .lines()
            .filter(|s| s.starts_with("cut "))
        {
            let w = vector(line);
            let price = witness(w);
            assert!(price >= 5940);
            let row: Vec<i64> = cols
                .iter()
                .map(|(_, _, c)| *c.get(&w).unwrap_or(&0))
                .collect();
            assert_eq!(
                line,
                format!(
                    "cut {w:?} cost {price} max {} coefficients {row:?}",
                    total[&w]
                )
            );
            checks.push((row, total[&w]));
        }
        assert_eq!(checks.len(), 27);
        // Cut the box by interval propagation in reverse package order.
        let mut grid = vec![(vec![0i64; 27], 0i64)];
        for j in (0..15).rev() {
            let mut next = vec![];
            for (p, size) in grid {
                for n in 0..=cols[j].1 {
                    let mut row = p.clone();
                    for (d, (a, _)) in row.iter_mut().zip(&checks) {
                        *d += a[j] * n;
                    }
                    if row.iter().zip(&checks).all(|(&v, (a, cap))| {
                        let (mut lo, mut hi) = (v, v);
                        for k in 0..j {
                            let t = a[k] * cols[k].1;
                            lo += t.min(0);
                            hi += t.max(0);
                        }
                        lo <= *cap && hi >= 0
                    }) {
                        let w = cols[j].0;
                        next.push((row, size + n * dim(w) * if w[4] == 0 { 1 } else { 2 }));
                    }
                }
            }
            grid = next;
        }
        let mut ok: Vec<_> = grid.iter().map(|(_, z)| *z).collect();
        ok.sort();
        assert_eq!(ok, [0, 65536]);
        println!("27 cuts agree including all prices; ordinary 65 multiplicity 1; surviving right dimensions {ok:?}");
        // Independently price the ten single-120 deficits. Use all candidate
        // neighbours and their signed effect, not just the greedy path.
        let mut demand = C::new();
        let mut score = 0;
        for l in include_str!("origin.log")
            .lines()
            .filter(|s| s.starts_with("price "))
        {
            let w = vector(l);
            let p: i64 = l
                .split("] ")
                .nth(1)
                .unwrap()
                .split(' ')
                .next()
                .unwrap()
                .parse()
                .unwrap();
            assert!(p > 0 && cols[2].2[&w] < 0);
            score -= p * cols[2].2[&w];
            for a in 0u32..32 {
                let u = plus(w, std::array::from_fn(|j| 2 * ((a >> j) & 1) as i32));
                if a.count_ones() % 2 == 0 && u.windows(2).all(|x| x[0] >= x[1]) {
                    put(&mut demand, u, p);
                }
            }
        }
        let mut tight = 0;
        for (&v, &n) in &demand {
            let cap = dim(v) * if v[4] == 0 { 1 } else { 2 };
            assert!(n <= cap);
            if n == cap {
                tight += 1
            }
        }
        assert_eq!(score, 272644);
        println!("single 120 dual certificate checked against {} possible positive contributors, {tight} tight, surplus >= {score}",demand.len());
    }
}
fn main() {
    audit::run()
}
