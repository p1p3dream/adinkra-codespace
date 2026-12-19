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
        let mut cand = std::collections::BTreeSet::<W>::new();
        for mask in 0..(9usize.pow(5)) {
            let w: W = std::array::from_fn(|i| (mask / 9usize.pow(i as u32) % 9) as i32);
            if w.windows(2).all(|p| p[0] >= p[1] && (p[0] - p[1]) % 2 == 0) {
                cand.insert(w);
            }
        }
        cand.extend([[9, 1, 1, 1, 1], [10, 0, 0, 0, 0], [11, 1, 1, 1, 1]]);
        assert_eq!(cand.len(), 185);
        let mut partners = 0;
        let mut live = 0;
        let mut check = String::new();
        for v in cand {
            let mut p = product(&s, v);
            if v[4] > 0 {
                let mut u = v;
                u[4] *= -1;
                for (k, b) in product(&s, u) {
                    put(&mut p, k, b)
                }
            }
            let a = lift(p);
            for &u in terms.keys().filter(|u| u[4] >= 0 && **u != v) {
                let mut q = product(&s, u);
                if u[4] > 0 {
                    let mut r = u;
                    r[4] *= -1;
                    for (k, b) in product(&s, r) {
                        put(&mut q, k, b)
                    }
                }
                let b = lift(q);
                let mut lo = (0, 1);
                let mut hi = (1, 0);
                let mut invalid = false;
                for k in a.keys().chain(b.keys()) {
                    if [[0; 5], [1; 5], [2, 2, 0, 0, 0]].contains(k) {
                        continue;
                    }
                    let x = *b.get(k).unwrap_or(&0);
                    let y = *a.get(k).unwrap_or(&0);
                    if x < 0 && y <= 0 || y < 0 && x <= 0 {
                        invalid = true;
                        break;
                    }
                    if x < 0 && -x * lo.1 > lo.0 * y {
                        lo = (-x, y)
                    }
                    if y < 0 && x * hi.1 < -hi.0 * y {
                        hi = (x, -y)
                    }
                }
                if invalid {
                    continue;
                }
                partners += 1;
                let expected = format!("possible {u:?} {v:?}");
                assert!(include_str!("support.log").contains(&expected));
                let mut right = lo.0 * hi.1 <= hi.0 * lo.1;
                for k in [[4, 0, 0, 0, 0], [2, 2, 2, 0, 0], [3, 1, 1, 1, 1]] {
                    let x = *b.get(&k).unwrap_or(&0);
                    let y = *a.get(&k).unwrap_or(&0);
                    if (x * lo.1 + y * lo.0).max(x * hi.1 + y * hi.0) <= 0 {
                        right = false
                    }
                }
                if right {
                    live += 1;
                    assert_eq!((u, v), ([1; 5], [3, 1, 1, 1, 1]));
                }
                check.push_str(&format!(
                    "{u:?} {v:?} ratio {lo:?} to {hi:?} passes necessary tests {right}\n"
                ));
            }
        }
        assert_eq!((partners, live), (8, 1));
        print!("{check}");
    }
}
fn main() {
    audit::run()
}
