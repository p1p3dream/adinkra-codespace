#[allow(dead_code)]
mod calc {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.rs");
    // Actual nonnull character on components, not on the commutant only.
    fn char120() -> C {
        let mut s = C::new();
        bump(&mut s, [0; 5], 1);
        for mask in (0u32..32).filter(|m| m.count_ones() % 2 == 0) {
            let w = std::array::from_fn(|j| 1 - 2 * ((mask >> j) & 1) as i16);
            for (u, k) in s.clone() {
                bump(&mut s, add(u, w), k);
            }
        }
        let mut vec = Vec::new();
        for j in 0..5 {
            for x in [-2, 2] {
                let mut w = [0; 5];
                w[j] = x;
                vec.push(w);
            }
        }
        let mut full = C::new();
        for i in 0..10 {
            for j in 0..i {
                for k in 0..j {
                    let v = add(add(vec[i], vec[j]), vec[k]);
                    for (&u, &n) in &s {
                        bump(&mut full, add(v, u), n)
                    }
                }
            }
        }
        assert_eq!(full.values().sum::<i64>(), 7864320);
        let h = d_ht(full);
        assert_eq!(h.iter().map(|(&w, &n)| n * dim(w, D)).sum::<i64>(), 7864320);
        for (&w, &n) in &h {
            let mut v = w;
            v[4] *= -1;
            assert_eq!(h.get(&v), Some(&n));
        }
        h
    }
    fn valid(w: W) -> bool {
        w[4] >= 0 && w.windows(2).all(|x| x[0] >= x[1])
    }
    fn shift(mask: u32) -> W {
        std::array::from_fn(|j| 2 * ((mask >> j) & 1) as i16)
    }
    fn cost(w: W) -> i64 {
        dim(w, D) * if w[4] > 0 { 2 } else { 1 }
    }
    pub fn run() {
        let h = char120();
        let mut inv = C::new();
        for (&w, &m) in &h {
            if w[4] < 0 {
                continue;
            }
            for mask in 0u32..32 {
                let a = sub(w, shift(mask));
                if valid(a) {
                    bump(&mut inv, a, m * (-1i64).pow(mask.count_ones()));
                }
            }
        }
        assert_eq!(
            inv.iter().map(|(&w, &n)| n * dim(w, B)).sum::<i64>(),
            7864320
        );
        let mut cuts = vec![];
        for (&w, &m) in &inv {
            if m < 0 {
                let slots: Vec<_> = (0u32..32)
                    .filter(|i| i.count_ones() % 2 == 0)
                    .map(|i| add(w, shift(i)))
                    .filter(|&v| valid(v))
                    .collect();
                let min = slots.iter().map(|&v| cost(v)).min().unwrap();
                println!("cut {w:?} deficit {} min {} bound {}", -m, min, -m * min);
                cuts.push((w, -m, slots));
            }
        }
        assert_eq!(cuts.len(), 10);
        // Greedy dual feasible weighting. Maximization is unnecessary.
        let mut left = C::new();
        let mut bound = [0i64; 2];
        cuts.sort_by_key(|(w, n, _)| (-*n, *w));
        for (w, n, slots) in &cuts {
            let price = slots
                .iter()
                .map(|&v| *left.entry(v).or_insert(cost(v)))
                .min()
                .unwrap();
            for &v in slots {
                bump(&mut left, v, -price)
            }
            println!("price {:?} {} x {}", w, price, n);
            bound[(w[0] % 2) as usize] += n * price;
        }
        assert!(left.values().all(|&k| k >= 0));
        println!(
            "surplus by tensor/spinor class {bound:?}, total >= {}, minimum fibre {}",
            bound[0] + bound[1],
            7864320 + bound[0] + bound[1]
        );
    }
}
fn main() {
    calc::run()
}
