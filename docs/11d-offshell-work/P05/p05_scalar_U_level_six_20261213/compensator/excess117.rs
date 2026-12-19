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
        let mut rows = vec![];
        for (&w, &m) in &a {
            if m >= 0 {
                continue;
            }
            let mut entries = C::new();
            for k in 0u32..32 {
                let v = add(w, std::array::from_fn(|j| 2 * ((k >> j) & 1) as i16));
                if v.windows(2).all(|x| x[0] >= x[1]) {
                    entries.insert(v, (-1i64).pow(k.count_ones()));
                }
            }
            rows.push((w, -m, entries));
        }
        let mut best = (0, C::new());
        for order in 0..8 {
            rows.sort_by_key(|(w, n, _)| {
                (
                    (if order & 1 == 0 { 0 } else { -*n }),
                    if order & 2 == 0 { 0 } else { price(*w) },
                    *w,
                )
            });
            if order & 4 != 0 {
                rows.reverse()
            }
            let mut slack = C::new();
            let mut dual = C::new();
            let mut obj = 0;
            for (w, n, cols) in &rows {
                let p = cols
                    .iter()
                    .filter(|(_, s)| **s == 1)
                    .map(|(&u, _)| *slack.entry(u).or_insert(price(u)))
                    .min()
                    .unwrap();
                assert!(p >= 0);
                for (&u, &s) in cols {
                    *slack.entry(u).or_insert(price(u)) -= s * p;
                }
                obj += p * n;
                dual.insert(*w, p);
            }
            assert!(slack.values().all(|&x| x >= 0));
            if obj > best.0 {
                best = (obj, dual);
            }
        }
        for (w, p) in best.1 {
            println!("row {w:?} {} {p}", -a[&w]);
        }
        println!(
            "negative rows {} excess {} minimum vertex fibre {} min connecting rank {}",
            rows.len(),
            best.0,
            best.0 + 73400320,
            best.0 - 88
        );
    }
}
fn main() {
    calc::run()
}
