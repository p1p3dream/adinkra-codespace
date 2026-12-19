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
        let mut generic = product(&s, [3, 3, 1, 1, 1]);
        for (x, k) in product(&s, [3, 3, 1, 1, -1]) {
            put(&mut generic, x, k);
        }
        assert_eq!(
            generic.iter().map(|(&x, &k)| dim(x) * k).sum::<i64>(),
            73400320
        );
        let a = lift(generic);
        let bank = include_str!("excess117.log");
        let mut prices = C::new();
        let mut slots = std::collections::BTreeSet::new();
        for l in bank.lines().filter(|s| s.starts_with("row ")) {
            let w = vector(l);
            let mut it = l
                .split(']')
                .nth(1)
                .unwrap()
                .split_whitespace()
                .map(|s| s.parse::<i64>().unwrap());
            assert_eq!(it.next(), Some(-a[&w]));
            let p = it.next().unwrap();
            assert!(p >= 0 && prices.insert(w, p).is_none());
            for i in 0..32 {
                let mut v = w;
                for j in 0..5 {
                    if i >> j & 1 == 1 {
                        v[j] += 2
                    }
                }
                if v.windows(2).all(|t| t[0] >= t[1]) {
                    slots.insert(v);
                }
            }
        }
        assert!(a.iter().all(|(w, &m)| (m < 0) == prices.contains_key(w)));
        let mut effects = Vec::new();
        for &v in &slots {
            let mut column = C::from([(v, 1)]);
            let mut other = v;
            other[4] *= -1;
            column.insert(other, 1);
            let cap = dim(v) * column.len() as i64;
            let l = lift(column);
            let use_of = |prices: &C| {
                prices
                    .iter()
                    .map(|(w, p)| l.get(w).copied().unwrap_or(0) * p)
                    .sum::<i64>()
            };
            assert!(use_of(&prices) <= cap, "bad budget on {v:?}");
            effects.push((v, cap, l));
        }
        let score = |p: &C| -p.iter().map(|(w, n)| n * a[w]).sum::<i64>();
        let sum = score(&prices);
        let tight = effects
            .iter()
            .filter(|(_, cap, l)| {
                prices
                    .iter()
                    .map(|(w, p)| l.get(w).copied().unwrap_or(0) * p)
                    .sum::<i64>()
                    == *cap
            })
            .count();
        println!(
            "exact branches {}, tight {}, rows {}, bound {sum}",
            slots.len(),
            tight,
            prices.len()
        );
        assert!(bank.ends_with(&format!(
            "negative rows {} excess {sum} minimum vertex fibre {} min connecting rank {}\n",
            prices.len(),
            sum + 73400320,
            sum - 88
        )));
        let mut rejected = 0;
        for (&w, _) in &prices {
            let mut bad = prices.clone();
            *bad.get_mut(&w).unwrap() += 1;
            if effects.iter().any(|(_, cap, l)| {
                bad.iter()
                    .map(|(w, p)| l.get(w).copied().unwrap_or(0) * p)
                    .sum::<i64>()
                    > *cap
            }) {
                rejected += 1
            }
        }
        println!("unit inflations violating a column: {rejected}; other mutations change the certified objective");
    }
}
fn main() {
    audit::run()
}
