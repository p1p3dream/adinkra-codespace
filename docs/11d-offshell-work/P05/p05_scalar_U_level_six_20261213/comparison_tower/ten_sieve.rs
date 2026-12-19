// Exterior decomposition directly in the representation ring by Adams operations.
use std::collections::BTreeMap as M;
type W = [i32; 5];
type R = M<W, i64>;
fn ext() -> Vec<R> {
    let rho = [9, 7, 5, 3, 1];
    let mut e = vec![R::from([([0; 5], 1)])];
    for k in 1..=16 {
        let mut v = R::new();
        for j in 1..=k {
            for (&u, &n) in &e[k - j] {
                for mask in 0..32 {
                    let mut b: W = std::array::from_fn(|i| {
                        u[i] + rho[i] + j as i32 * (1 - 2 * ((mask >> i) & 1))
                    });
                    let mut f = if j % 2 == 1 { n } else { -n };
                    for i in 0..5 {
                        if b[i] < 0 {
                            f = -f;
                            b[i] = -b[i]
                        }
                        if b[i] == 0 {
                            f = 0
                        }
                        for t in 0..i {
                            if b[t] == b[i] {
                                f = 0
                            }
                            if b[t] < b[i] {
                                f = -f
                            }
                        }
                    }
                    if f == 0 {
                        continue;
                    }
                    b.sort_unstable_by(|a, b| b.cmp(a));
                    *v.entry(std::array::from_fn(|i| b[i] - rho[i])).or_default() += f;
                }
            }
        }
        v.retain(|_, n| *n != 0);
        for a in v.values_mut() {
            assert!(*a > 0 && *a % k as i64 == 0);
            *a /= k as i64
        }
        e.push(v)
    }
    for k in (2..=16).rev() {
        let (l, h) = e.split_at_mut(k);
        for (&u, &m) in &l[k - 2] {
            let n = h[0].get_mut(&u).unwrap();
            *n -= m;
            assert!(*n >= 0);
        }
        h[0].retain(|_, v| *v != 0);
    }
    e
}
fn q(u: W) -> i32 {
    (0..5).map(|i| u[i] * (u[i] + 18 - 4 * i as i32)).sum()
}
mod table {
    include!("c1_layer.rs");
    pub fn load() -> Vec<(i64, super::R)> {
        let pk = [
            [0; 5],
            [2, 0, 0, 0, 0],
            [1; 5],
            [2, 2, 0, 0, 0],
            [4, 0, 0, 0, 0],
            [2, 2, 2, 0, 0],
            [2, 2, 2, 2, 0],
            [6, 0, 0, 0, 0],
            [2; 5],
            [3, 1, 1, 1, 1],
            [4, 2, 0, 0, 0],
        ];
        let p = prices().1;
        include_str!("ten_next_band.log")
            .lines()
            .filter_map(|l| {
                let v = nums(l);
                if v[0] > 659 {
                    return None;
                }
                let m = p
                    .iter()
                    .map(|(u, b)| {
                        (
                            u.map(|x| x as i32),
                            pk.iter()
                                .zip(&v[1..12])
                                .map(|(w, n)| n * b.get(w).copied().unwrap_or(0))
                                .sum::<i64>(),
                        )
                    })
                    .filter(|(_, n)| *n > 0)
                    .collect();
                Some((v[0], m))
            })
            .collect()
    }
}
fn main() {
    for (d, m) in table::load() {
        let [a, v, g, b, s, t, x, y, z, r] = [
            [0; 5],
            [2, 0, 0, 0, 0],
            [3, 1, 1, 1, 1],
            [1; 5],
            [2, 2, 2, 0, 0],
            [2, 2, 2, 2, 0],
            [3, 3, 1, 1, 1],
            [3; 5],
            [4, 4, 0, 0, 0],
            [2; 5],
        ]
        .map(|w| m.get(&w).copied().unwrap_or_default());
        let mut sing = vec![];
        for (w, n) in &m {
            if w[1] == 0 {
                sing.extend(vec![w[0] / 2; *n as usize]);
            }
        }
        let result = if a > s.min(t).min(x) {
            "pair"
        } else if a == 1 && s == 1 && t == 1 && z == 0 {
            "four"
        } else if a == 2 && s == 2 && t == 2 && x == 2 && y < 4 {
            "five"
        } else if sing
            .iter()
            .any(|&u| sing.iter().filter(|&&j| (u - j).abs() <= 1).count() == 1)
            && sing
                .iter()
                .all(|&u| sing.iter().filter(|&&j| j == u).count() == 1)
        {
            "axis"
        } else {
            "open"
        };
        println!(
            "{d} {result} [scalar,V,320,S,pairs,1408,4224,1144,462] {:?} sing {sing:?}",
            [a, v, g, b, s, t, x, y, z, r]
        );
        if d == 550 {
            let text = m
                .iter()
                .map(|(w, n)| format!("{w:?} {n}\n"))
                .collect::<String>();
            std::fs::write(std::env::args().nth(1).unwrap(), text).unwrap();
        }
    }
}
