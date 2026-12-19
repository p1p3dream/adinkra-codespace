#[allow(dead_code)]
mod calc {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.rs");
    fn price(w: W) -> i64 {
        dim(w, D) * if w[4] != 0 { 2 } else { 1 }
    }
    pub fn run() {
        let mut ch = C::new();
        bump(&mut ch, [0; 5], 1);
        for mask in (0u32..32).filter(|i| i.count_ones() % 2 == 0) {
            let w = std::array::from_fn(|j| 2 * ((mask >> j) & 1) as i16 - 1);
            for (v, m) in ch.clone() {
                bump(&mut ch, add(w, v), m)
            }
        }
        for j in 0..5 {
            let a = std::mem::take(&mut ch);
            for (w, m) in a {
                for s in [-1, 1] {
                    let mut x = w;
                    x[j] += s;
                    bump(&mut ch, x, m * s as i64)
                }
            }
            ch.retain(|_, m| *m != 0);
        }
        let mut a = C::new();
        for s in [-1, 1] {
            let w = [3, 3, 1, 1, s];
            assert_eq!(dim(w, D), 560);
            for (&v, &m) in &ch {
                if let Some((b, k)) = fold(add(add(w, D), v)) {
                    bump(&mut a, b, m * k)
                }
            }
        }
        a.retain(|_, m| *m != 0);
        assert_eq!(
            a.iter().map(|(&w, &n)| n * dim(w, B)).sum::<i64>(),
            73400320
        );
        let mut primal = C::new();
        let mut residual = a.clone();
        while let Some((w, m)) = residual
            .iter()
            .rev()
            .find(|(_, k)| **k < 0)
            .map(|(&w, &m)| (w, m))
        {
            assert!(primal.insert(w, -m).is_none());
            for mask in 0u32..32 {
                let v = sub(w, std::array::from_fn(|j| 2 * ((mask >> j) & 1) as i16));
                if v[4] >= 0 && v.windows(2).all(|x| x[0] >= x[1]) {
                    bump(&mut residual, v, -m * (-1i64).pow(mask.count_ones()));
                }
            }
        }
        let mut dual = C::new();
        for (&v, &m) in &primal {
            let mut p = price(v);
            for mask in 1u32..32 {
                let u = sub(v, std::array::from_fn(|j| 2 * ((mask >> j) & 1) as i16));
                p -= dual.get(&u).copied().unwrap_or_default() * (-1i64).pow(mask.count_ones());
            }
            println!("certificate {v:?} {m} {p} {}", a.get(&v).unwrap_or(&0));
            dual.insert(v, p);
        }
        let mut lhs = C::new();
        for (&w, &p) in &dual {
            for mask in 0u32..32 {
                let v = add(w, std::array::from_fn(|j| 2 * ((mask >> j) & 1) as i16));
                if v.windows(2).all(|x| x[0] >= x[1]) {
                    bump(&mut lhs, v, p * (-1i64).pow(mask.count_ones()));
                }
            }
        }
        let bound = primal.iter().map(|(&v, &m)| m * price(v)).sum::<i64>();
        let dualval = -dual
            .iter()
            .map(|(w, &p)| p * a.get(w).copied().unwrap_or_default())
            .sum::<i64>();
        let violations = lhs
            .iter()
            .filter(|(&w, &n)| n > price(w))
            .collect::<Vec<_>>();
        println!(
            "primal {bound} dual {dualval} columns {} violations {violations:?}",
            lhs.len()
        );
        assert_eq!(bound, dualval);
        assert!(violations.is_empty() && dual.values().all(|&p| p >= 0));
        assert!(residual.values().all(|&m| m >= 0));
        assert_eq!(
            residual.iter().map(|(&w, &m)| dim(w, B) * m).sum::<i64>(),
            73400320 + bound
        );
        println!("fibre {} connecting rank {}", 73400320 + bound, bound - 88);
    }
}
fn main() {
    calc::run()
}
