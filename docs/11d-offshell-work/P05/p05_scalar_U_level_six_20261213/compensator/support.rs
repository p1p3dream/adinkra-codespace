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
        let mut all = vec![];
        for n in 0..=8 {
            for a in (n % 2..=n).step_by(2) {
                for b in (n % 2..=a).step_by(2) {
                    for c in (n % 2..=b).step_by(2) {
                        for d in (n % 2..=c).step_by(2) {
                            all.push([n, a, b, c, d]);
                        }
                    }
                }
            }
        }
        for n in 9..=11 {
            all.push([n, n % 2, n % 2, n % 2, n % 2]);
        }
        let mut cols = Map::new();
        for v in all {
            let mut f = C::new();
            for eps in [1, -1] {
                if eps < 0 && v[4] == 0 {
                    continue;
                }
                let mut a = v;
                a[4] *= eps;
                for (&w, &m) in &raw {
                    if let Some((u, s)) = fold(add(add(a, D), w)) {
                        bump(&mut f, u, s * m);
                    }
                }
            }
            f.retain(|_, x| *x != 0);
            assert_eq!(
                f.iter().map(|(&w, a)| dim(w, B) * a).sum::<i64>(),
                65536 * cost(v)
            );
            cols.insert(v, f);
        }
        let mut remain = 0;
        for (x, _) in types {
            let a = &cols[&x];
            let mut count = 0;
            let skip = |u: W| matches!(u, [0, 0, 0, 0, 0] | [1, 1, 1, 1, 1] | [2, 2, 0, 0, 0]);
            for (y, b) in &cols {
                if x == *y {
                    continue;
                }
                if [(&a, b), (&b, a)].iter().any(|(p, q)| {
                    p.iter()
                        .any(|(&u, &m)| !skip(u) && m < 0 && q.get(&u).copied().unwrap_or(0) <= 0)
                }) {
                    continue;
                }
                count += 1;
                println!("possible {x:?} {y:?}");
                let mut low = (0, 1);
                let mut hi = (1, 0);
                for u in a.keys().chain(b.keys()) {
                    if skip(*u) {
                        continue;
                    }
                    let p = *a.get(u).unwrap_or(&0);
                    let q = *b.get(u).unwrap_or(&0);
                    if p < 0 && -p * low.1 > low.0 * q {
                        low = (-p, q);
                    }
                    if q < 0 && p * hi.1 < hi.0 * (-q) {
                        hi = (p, -q);
                    }
                }
                println!(
                    "y/x {:?}..{:?}, W rows {:?}",
                    low,
                    hi,
                    [
                        [4, 0, 0, 0, 0],
                        [2, 2, 2, 0, 0],
                        [3, 1, 1, 1, 1],
                        [2, 2, 0, 0, 0]
                    ]
                    .map(|u| (*a.get(&u).unwrap_or(&0), *b.get(&u).unwrap_or(&0)))
                );
            }
            println!("anchor {x:?} other choices {count}/{}", cols.len() - 1);
            remain += count;
        }
        println!("ordered survivors {remain}");
    }
}
fn main() {
    calc::run()
}
