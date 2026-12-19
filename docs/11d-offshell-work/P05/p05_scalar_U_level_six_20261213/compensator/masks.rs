// Vertex deficit budget for a literal quotient on one non-null line.
#[allow(dead_code)]
mod calc {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.rs");
    fn cost(a: W) -> i64 {
        dim(a, D) * if a[4] > 0 { 2 } else { 1 }
    }
    fn min_extra(a: W) -> i64 {
        (0u32..32)
            .filter_map(|mask| {
                let b = add(a, std::array::from_fn(|i| 2 * ((mask >> i) & 1) as i16));
                b.windows(2).all(|x| x[0] >= x[1]).then(|| cost(b))
            })
            .min()
            .unwrap()
    }
    fn labels() -> Vec<(W, i64)> {
        include_str!("../mixed/sieve.log")
            .lines()
            .filter(|s| s.starts_with("weights"))
            .map(|s| {
                let v: Vec<i16> = s
                    .split('[')
                    .nth(1)
                    .unwrap()
                    .split(']')
                    .next()
                    .unwrap()
                    .split(", ")
                    .map(|a| a.parse().unwrap())
                    .collect();
                let x: W = v.try_into().unwrap();
                let m = if x[4] == 0 && !s.contains("layers [8]") {
                    2
                } else {
                    1
                };
                (x, m)
            })
            .collect()
    }
    pub fn run() {
        let types = labels();
        assert_eq!(types.len(), 15);
        let mut raw = C::new();
        bump(&mut raw, [0; 5], 1);
        for b in (0u32..32).filter(|x| x.count_ones() % 2 == 0) {
            let w = std::array::from_fn(|i| 1 - 2 * ((b >> i) & 1) as i16);
            for (v, m) in raw.clone() {
                bump(&mut raw, add(w, v), m)
            }
        }
        // Multiply by short-root denominator in stages.
        for j in 0..5 {
            let old = std::mem::take(&mut raw);
            for (w, k) in old {
                for sign in [-1i16, 1] {
                    let mut a = w;
                    a[j] += sign;
                    bump(&mut raw, a, k * sign as i64);
                }
            }
            raw.retain(|_, m| *m != 0)
        }
        let mut rows = Map::<W, [i64; 15]>::new();
        for (i, &(v, _)) in types.iter().enumerate() {
            for eps in [1, -1] {
                if eps < 0 && v[4] == 0 {
                    continue;
                }
                let mut a = v;
                a[4] *= eps;
                for (&w, &m) in &raw {
                    if let Some((u, s)) = fold(add(add(a, D), w)) {
                        rows.entry(u).or_default()[i] += s * m
                    }
                }
            }
            assert_eq!(
                rows.iter().map(|(&w, a)| dim(w, B) * a[i]).sum::<i64>(),
                65536 * cost(v)
            );
        }
        let layers = [0, 1, 2, 3, 5, 4, 4, 6, 8, 5, 7, 6, 8, 7, 8];
        let mut negative = 0;
        let mut edge = 0;
        let mut both = 0;
        let mut witnesses = Map::new();
        for m in 1usize..511 {
            let mut high = 0;
            let v: [i64; 15] = std::array::from_fn(|j| {
                let k = layers[j];
                let (w, n) = types[j];
                let r = if (m >> k) & 1 == 1 { n } else { 0 };
                if w[0] == 8 {
                    high += r;
                }
                r
            });
            let min = rows
                .iter()
                .map(|(w, a)| (a.iter().zip(v).map(|(x, y)| x * y).sum::<i64>(), *w))
                .min()
                .unwrap();
            assert_eq!(high, ((m >> 8) & 1) as i64);
            if min.0 < 0 {
                negative += 1;
                *witnesses.entry(min.1).or_insert(0) += 1;
            }
            if high > 0 {
                edge += 1;
                if min.0 < 0 {
                    both += 1;
                }
            }
            assert!(min.0 < 0 || high > 0);
        }
        println!(
            "negative lifts {negative}, high-weight cuts {edge}, both {both}; union {}",
            negative + edge - both
        );
        println!("negative rows {witnesses:?}");
        assert_eq!((negative, edge, both), (507, 255, 252));
    }
}
fn main() {
    calc::run()
}
