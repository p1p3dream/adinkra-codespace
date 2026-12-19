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
    let mut cases = 0;
    for (d, m) in table::load() {
        if d != 606 {
            continue;
        }
        cases += 1;
        let types = [
            [0; 5],
            [2, 0, 0, 0, 0],
            [2, 2, 0, 0, 0],
            [2, 2, 2, 0, 0],
            [2, 2, 2, 2, 0],
            [2; 5],
            [1; 5],
            [3, 1, 1, 1, 1],
            [3, 3, 1, 1, 1],
            [3; 5],
            [4, 4, 0, 0, 0],
        ]
        .map(|w| m.get(&w).copied().unwrap_or(0));
        println!("forms, S,320,1408,4224,1144 {types:?}");
        let [a, _, _, s, t, _, b, _, x, y, _] = types;
        assert_eq!((a, b, x, y), (1, 2, 2, 2));
        assert_eq!((s, t), if cases == 1 { (2, 2) } else { (2, 1) });
    }
    assert_eq!(cases, 2);
    for (w, c) in [([3, 3, 1, 1, 1], 135), ([3, 3, 3, 1, 1], 163)] {
        assert_eq!(q(w), c);
        let n = 330 + c - 165;
        assert!(96 * 3 < n && n < 112 * 3);
        println!("triple {w:?}: pair mean {n}/3");
    }
    for (w, c) in [
        ([4, 2, 2, 2, 2], 168),
        ([4, 4, 0, 0, 0], 160),
        ([4, 4, 2, 0, 0], 184),
        ([4, 4, 2, 2, 2], 208),
        ([4, 4, 4, 0, 0], 216),
    ] {
        assert_eq!(q(w), c);
        let n = 330 + c - 220;
        println!("four {w:?} triple mean {n}/2");
    }
}
