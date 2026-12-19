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
        let mut tests = vec![];
        for (w, a) in rows {
            if !a.iter().any(|&k| k < 0) {
                continue;
            }
            let max: i64 = a.iter().zip(&types).map(|(k, (_, m))| k * m).sum();
            assert!(max >= 0);
            tests.push((min_extra(w), w, a, max));
        }
        tests.sort();
        tests.reverse();
        // At any row with cost > budget there is *no* vertex correction.
        let n = types.iter().map(|x| x.1 + 1).product::<i64>();
        assert_eq!(n, 165888);
        let mut tally = Map::<i64, usize>::new();
        let mut examples = Map::new();
        let mut active = vec![];
        for mut k in 1..n - 1 {
            let v: [i64; 15] = std::array::from_fn(|i| {
                let radix = types[i].1 + 1;
                let z = k % radix;
                k /= radix;
                z
            });
            let stop = tests
                .iter()
                .position(|(_, _, a, h)| {
                    let b: i64 = a.iter().zip(v).map(|(x, y)| x * y).sum();
                    b < 0 || b > *h
                })
                .unwrap();
            let c = tests[stop].0;
            *tally.entry(c).or_default() += 1;
            examples.entry(c).or_insert(v);
            active.push(stop)
        }
        println!(
            "{} proper nonzero inventories, {} potentially obstructing rows",
            n - 2,
            tests.len()
        );
        println!("first failed row by descending cost {tally:?}");
        active.sort();
        active.dedup();
        println!(
            "smallest forced cost and one inventory: {:?}, after {} distinct cuts",
            examples.first_key_value().unwrap(),
            active.len()
        );
        for j in active {
            let (c, w, a, h) = tests[j];
            println!("cut {w:?} cost {c} max {h} coefficients {a:?}");
        }
    }
}
fn main() {
    calc::run()
}
