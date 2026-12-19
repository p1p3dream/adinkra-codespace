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
        let a = lift(generic.clone());
        let mut dual = C::new();
        let mut extra = C::new();
        let mut slots = std::collections::BTreeSet::new();
        for line in include_str!("sharp117.log")
            .lines()
            .filter(|s| s.starts_with("certificate "))
        {
            let w = vector(line);
            let vals: Vec<i64> = line
                .split(']')
                .nth(1)
                .unwrap()
                .split_whitespace()
                .map(|i| i.parse().unwrap())
                .collect();
            let (n, p) = (vals[0], vals[1]);
            assert_eq!(a.get(&w).copied().unwrap_or(0), vals[2]);
            assert!(n > 0 && p > 0 && dual.insert(w, p).is_none());
            for k in 0..32 {
                let mut v = w;
                for j in 0..5 {
                    v[j] += 2 * ((k >> j) & 1);
                }
                if v.windows(2).all(|x| x[0] >= x[1]) {
                    slots.insert(v);
                }
            }
            extra.insert(w, n);
            let mut v = w;
            v[4] *= -1;
            extra.insert(v, n);
        }
        let cost = extra.iter().map(|(&w, &n)| n * dim(w)).sum::<i64>();
        let pair = |z: &C| {
            dual.iter()
                .map(|(w, &p)| p * z.get(w).copied().unwrap_or(0))
                .sum::<i64>()
        };
        let value = -pair(&a);
        assert_eq!(cost, value);
        let mut v0 = generic.clone();
        for (&v, &m) in &extra {
            put(&mut v0, v, m)
        }
        let b = lift(v0.clone());
        assert!(b.values().all(|&n| n >= 0) && pair(&b) == 0);
        for (&w, &n) in &b {
            lower(0, &mut [0; 5], w, &mut v0, n);
        }
        assert!(v0.values().all(|&v| v == 0));
        let mut tight = 0;
        for &w in &slots {
            let mut v = w;
            v[4] *= -1;
            let c = C::from([(w, 1), (v, 1)]);
            let cap = c.len() as i64 * dim(w);
            let y = pair(&lift(c));
            assert!(y <= cap);
            if y == cap {
                tight += 1;
            }
            if extra.contains_key(&w) {
                assert_eq!(y, cap)
            }
        }
        let mut rejected = 0;
        for &w in dual.keys() {
            let mut v = w;
            v[4] *= -1;
            let mut trial = generic.clone();
            for (&x, &n) in &extra {
                put(&mut trial, x, n - i64::from(x == w || x == v));
            }
            assert!(lift(trial).values().any(|&m| m < 0));
            rejected += 1;
        }
        println!("primal {cost} dual {value} candidates {} tight {tight} deletions rejected {rejected} complete rebranch exact", slots.len());
        assert_eq!((cost, slots.len(), rejected), (58672, 74, 9));
    }
}
fn main() {
    audit::run()
}
