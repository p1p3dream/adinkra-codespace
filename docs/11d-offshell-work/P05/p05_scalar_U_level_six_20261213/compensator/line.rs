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
        // Explicit interlacing inverse for the small line spectrum.
        let sing = [0; 5];
        let vec = [2, 0, 0, 0, 0];
        let traceless = [4, 0, 0, 0, 0];
        let two = [2, 2, 0, 0, 0];
        let three = [2, 2, 2, 0, 0];
        let half = [1; 5];
        let rs = [3, 1, 1, 1, 1];
        let small = [sing, vec, traceless, two, three, half, rs];
        let mut ch = C::new();
        for w in [sing, traceless, three, half, rs] {
            lower(0, &mut [0; 5], w, &mut ch, -1);
        }
        let slots = [2, 1, 1, 1, 1, 2, 1];
        let mut chk = C::new();
        for (&w, &n) in small.iter().zip(&slots) {
            let mut term = C::from([(w, 1)]);
            if w[4] > 0 {
                let mut t = w;
                t[4] *= -1;
                term.insert(t, 1);
            }
            let b = lift(term.clone());
            assert!(b.keys().all(|x| small.contains(x)));
            let value = *b.get(&two).unwrap_or(&0);
            assert_eq!(value, i64::from(w == two) - i64::from(w == three));
            println!("{w:?} -> {b:?}");
            for (x, y) in term {
                put(&mut chk, x, n * y);
            }
        }
        assert_eq!(ch, chk);
        let ds = small.map(|w| if w[4] > 0 { 2 * dim(w) } else { dim(w) });
        assert_eq!(ds, [1, 10, 54, 45, 120, 32, 288]);
        assert_eq!(ds.iter().zip(slots).map(|(d, x)| d * x).sum::<i64>(), 583);
        let mut n = 0;
        let mut both = 0;
        let mut keep = 0;
        for mut k in 0..slots.iter().map(|x| x + 1).product::<i64>() {
            let x: [i64; 7] = std::array::from_fn(|i| {
                let t = k % (1 + slots[i]);
                k /= 1 + slots[i];
                t
            });
            n += 1;
            if x[3] != x[4] {
                continue;
            }
            both += 1;
            if ds.iter().zip(x).map(|(d, t)| d * t).sum::<i64>() == 88 {
                println!("88 permits {x:?}");
                keep += 1;
            }
        }
        assert_eq!((n, both, keep), (288, 144, 1));
        // L(S N) - d U must vanish on absent rows not in the small list
        // and on the pinned high rows. Compute a genuine integer unit minor.
        let mut keys = std::collections::BTreeSet::new();
        for (_, _, c) in &cols {
            keys.extend(c.keys().copied());
        }
        let mut piv = vec![vec![0i128; 15]; 15];
        let mut determinant = 1i128;
        for &w in keys.iter().rev() {
            if small.contains(&w) {
                continue;
            }
            if total.get(&w).copied().unwrap_or(0) != 0 && w[0] < 13 && w != [12, 2, 2, 2, 0] {
                continue;
            }
            let mut r = cols
                .iter()
                .map(|(_, _, m)| *m.get(&w).unwrap_or(&0) as i128)
                .collect::<Vec<_>>();
            for j in 0..15 {
                if r[j] == 0 {
                    continue;
                }
                if piv[j][j] == 0 {
                    assert_eq!(r[j].abs(), 1);
                    determinant *= r[j];
                    println!("pivot {j} {w:?} {}", r[j]);
                    piv[j] = r;
                    break;
                }
                let h = r[j] * piv[j][j];
                for i in j..15 {
                    r[i] -= h * piv[j][i];
                }
            }
        }
        assert!((0..15).all(|i| piv[i][i] != 0));
        println!("15 pivots, pivot-ordered determinant {determinant}; {n} origin subcharacters, {both} pass equality; {keep} at loss 88");
    }
}
fn main() {
    audit::run()
}
