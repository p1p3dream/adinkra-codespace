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
    pub fn run() {
        let mut s = C::new();
        put(&mut s, [0; 5], 1);
        for i in (0u32..32).filter(|a| a.count_ones() % 2 == 0) {
            let u = std::array::from_fn(|j| 1 - 2 * ((i >> j) & 1) as i32);
            for (w, n) in s.clone() {
                put(&mut s, plus(w, u), n)
            }
        }
        for (i, line) in include_str!("three.log").lines().take(14).enumerate() {
            let a = line
                .split(" rays")
                .next()
                .unwrap()
                .split(|c: char| !c.is_ascii_digit())
                .filter_map(|x| x.parse::<i32>().ok())
                .collect::<Vec<_>>();
            let u: Vec<W> = a.chunks(5).map(|u| u.try_into().unwrap()).collect();
            let cost: Vec<_> = u
                .iter()
                .map(|&x| dim(x) * if x[4] == 0 { 1 } else { 2 })
                .collect();
            let cols = u
                .iter()
                .map(|&x| {
                    let mut p = product(&s, x);
                    if x[4] > 0 {
                        let mut v = x;
                        v[4] *= -1;
                        for (k, b) in product(&s, v) {
                            put(&mut p, k, b)
                        }
                    }
                    lift(p)
                })
                .collect::<Vec<_>>();
            let t = [
                [4, 0, 0, 0, 0],
                [2, 2, 2, 0, 0],
                [3, 1, 1, 1, 1],
                [2, 2, 0, 0, 0],
            ];
            let marks = t.map(|v| {
                cols.iter()
                    .map(|p| p.get(&v).copied().unwrap_or(0))
                    .collect::<Vec<_>>()
            });
            println!(
                "{} costs {cost:?}, min {}, 65/165/320/55 {marks:?}",
                i + 1,
                cost.iter().sum::<i64>()
            );
            if i == 3 {
                let keys = cols
                    .iter()
                    .flat_map(|p| p.keys())
                    .collect::<std::collections::BTreeSet<_>>();
                for y in 1..=6 {
                    for x in 1..=12 {
                        let m = [x, y, 1];
                        let f = |v: &W| {
                            cols.iter()
                                .zip(m)
                                .map(|(c, k)| k * c.get(v).copied().unwrap_or(0))
                                .sum::<i64>()
                        };
                        if keys.iter().all(|v| f(v) >= 0 - i64::from(**v == t[3]))
                            && t[..3].iter().all(|v| f(v) > 0)
                        {
                            let total = cost.iter().zip(m).map(|(p, q)| p * q).sum::<i64>();
                            println!("first triple {m:?} cost {total}, generic {}", total * 65536);
                            break;
                        }
                    }
                }
            }
        }
    }
}
fn main() {
    audit::run()
}
