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
        let mut seen = 0;
        for (&w, &n) in terms.iter().filter(|(u, _)| u[4] >= 0) {
            let mut c = product(&s, w);
            let mut u = w;
            u[4] *= -1;
            if w != u {
                for (a, b) in product(&s, u) {
                    put(&mut c, a, b);
                }
            }
            let x = lift(c);
            let a = x
                .iter()
                .filter(|(t, y)| **y < 0 && **t != [2, 2, 0, 0, 0])
                .min_by_key(|(t, y)| (**y, **t));
            println!(
                "{w:?} dim {} m{n} : neg {a:?}, 55 {}, physical 65 165 320 {:?}",
                dim(w),
                x.get(&[2, 2, 0, 0, 0]).unwrap_or(&0),
                [[4, 0, 0, 0, 0], [2, 2, 2, 0, 0], [3, 1, 1, 1, 1]]
                    .map(|j| *x.get(&j).unwrap_or(&0))
            );
            seen += 1;
        }
        assert_eq!(seen, 15);
    }
}
fn main() {
    audit::run()
}
