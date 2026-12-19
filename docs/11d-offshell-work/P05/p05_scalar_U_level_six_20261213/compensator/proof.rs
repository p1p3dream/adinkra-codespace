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
        let tor = [[0; 5], [2, 2, 0, 0, 0], [1; 5]];
        let need = [[4, 0, 0, 0, 0], [2, 2, 2, 0, 0], [3, 1, 1, 1, 1]];
        assert_eq!(tor.map(|w| dim(w, B)), [1, 55, 32]);
        assert_eq!(need.map(|w| dim(w, B)), [65, 165, 320]);
        let mut table = vec![];
        for w in tor.into_iter().chain(need) {
            rows.entry(w).or_default();
        }
        for (w, a) in rows {
            let u: i64 = a.iter().zip(&types).map(|(t, (_, n))| t * n).sum();
            assert!(u >= 0);
            table.push((w, a, u, dim(w, B)));
        }
        let mut pivot = vec![vec![0i128; 16 + table.len()]; 16];
        for (i, &(w, a, u, _)) in table.iter().enumerate().rev() {
            if !(u == 0 || w[0] >= 13 || w == [12, 2, 2, 2, 0]) {
                continue;
            }
            let mut x = vec![0i128; 16 + table.len()];
            for k in 0..15 {
                x[k] = a[k] as i128;
            }
            x[15] = i128::from(tor.contains(&w));
            x[16 + i] = 1;
            for j in 0..16 {
                if x[j] == 0 {
                    continue;
                }
                if pivot[j][j] == 0 {
                    let p = x[j];
                    println!("pivot {j} {w:?} {p}");
                    if j == 15 {
                        for (t, r) in x[16..].iter().enumerate() {
                            if *r != 0 {
                                println!(
                                    "price {} {:?} cap {} {:?}",
                                    r, table[t].0, table[t].2, table[t].1
                                );
                            }
                        }
                    }
                    pivot[j] = x;
                    break;
                }
                let (b, c) = (pivot[j][j], x[j]);
                for k in j..x.len() {
                    x[k] = x[k] * b - c * pivot[j][k];
                }
            }
        }
        assert_ne!(pivot[15][15], 0);
    }
}
fn main() {
    calc::run()
}
