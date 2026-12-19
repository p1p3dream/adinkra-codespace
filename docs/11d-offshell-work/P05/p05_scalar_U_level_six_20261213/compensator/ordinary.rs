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
        table.sort_by_key(|(_, a, _, _)| a.iter().min().copied().unwrap());
        let l = types.iter().map(|x| x.1 + 1).product::<i64>();
        let mut feasible = vec![];
        let mut viable = vec![];
        let mut spare = vec![];
        'inv: for id in 1..l - 1 {
            let mut j = id;
            let v: [i64; 15] = std::array::from_fn(|i| {
                let base = types[i].1 + 1;
                let n = j % base;
                j /= base;
                n
            });
            let n = v
                .iter()
                .zip(&types)
                .map(|(t, (w, _))| t * cost(*w))
                .sum::<i64>();
            let (mut gap, mut outside, mut copies, mut positive, mut full, mut check) =
                (0, 0, 0, true, true, 0);
            for &(w, row, u, d) in &table {
                let x: i64 = row.iter().zip(v).map(|(a, b)| a * b).sum();
                let y = x + i64::from(tor.contains(&w));
                if y < 0 {
                    continue 'inv;
                }
                positive &= x >= 0;
                full &= x + i64::from(w == tor[1]) >= i64::from(need.contains(&w));
                check += y * d;
                gap += (y - u).max(0) * d;
                if u == 0 {
                    outside += y * d;
                } else {
                    copies = copies.max((y + u - 1) / u);
                }
            }
            assert_eq!(check, n * 65536 + 88);
            if outside > 0 {
                copies = -1;
            }
            let rec = (n, gap, outside, copies, positive, id, v);
            feasible.push(rec);
            if full {
                viable.push(rec);
            }
            if full && outside == 0 {
                spare.push(rec);
            }
        }
        for (name, mut r) in [
            ("Tor only", feasible),
            ("plus 583", viable),
            ("plus scalar support", spare),
        ] {
            r.sort();
            println!(
                "{} {} new {} min {:?} cheapest {:?} out {:?} copies {:?}",
                name,
                r.len(),
                r.iter().filter(|x| !x.4).count(),
                r.first(),
                r.iter().min_by_key(|x| x.1),
                r.iter().min_by_key(|x| x.2),
                r.iter().min_by_key(|x| x.3)
            );
            if name == "plus 583" {
                for (n, gap, outside, copies, _, id, _) in r {
                    println!("pass {id} {n} {gap} {outside} {copies}");
                }
            }
        }
    }
}
fn main() {
    calc::run()
}
