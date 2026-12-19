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
        let n = types.iter().map(|x| x.1 + 1).product::<i64>();
        let mut seen = 0;
        let mut cheapest = (i64::MAX, 0);
        let mut loss = (i64::MAX, 0);
        let mut tiny = vec![];
        let mut ds = vec![];
        for mut k in 1..n - 1 {
            let v: [i64; 15] = std::array::from_fn(|j| {
                let d = types[j].1 + 1;
                let r = k % d;
                k /= d;
                r
            });
            let mut miss = 0i64;
            let mut out = vec![];
            let mut ok = true;
            for (&w, row) in &rows {
                let b: i64 = row.iter().zip(v).map(|(m, x)| m * x).sum();
                if b < 0 {
                    ok = false;
                    break;
                }
                let a: i64 = row.iter().zip(&types).map(|(m, t)| m * t.1).sum();
                if b > a {
                    let delta = dim(w, B) * (b - a);
                    miss += delta;
                    out.push((w, b - a, delta));
                }
            }
            if ok {
                seen += 1;
                let cost = v
                    .iter()
                    .zip(&types)
                    .map(|(m, (w, _))| m * cost(*w))
                    .sum::<i64>();
                if cost < cheapest.0 {
                    cheapest = (cost, miss);
                    tiny = out.clone();
                }
                if miss < loss.0 {
                    loss = (miss, cost);
                    ds = out;
                }
            }
        }
        println!("valid {seen}, least (size, defect) {cheapest:?} {tiny:?}, least (defect,size) {loss:?} {ds:?}");
        assert_eq!(seen, 657);
        assert_eq!(cheapest, (21030, 2594802));
        assert_eq!(loss, (24080, 65535));
    }
}
fn main() {
    calc::run()
}
