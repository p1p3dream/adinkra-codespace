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
fn main() {
    let p = ext();
    let y0 = [3, 3, 1, 1, 1];
    assert_eq!(
        [y0, [2, 0, 0, 0, 0], [1; 5], [3, 1, 1, 1, 1]].map(q),
        [135, 40, 55, 99]
    );
    for y in [y0, [3; 5]] {
        println!("head {y:?}");
        let mut levels = vec![];
        for k in 1..=16 {
            let v = p[k]
                .keys()
                .filter(|w| (0..5).map(|i: usize| (y[i] - w[i]).abs()).sum::<i32>() <= 2)
                .copied()
                .collect::<Vec<_>>();
            if v.is_empty() {
                continue;
            }
            levels.push(k);
            let n = k as i32;
            let a = v
                .iter()
                .map(|&w| 95 * n + q(y) - 40 - q(w))
                .collect::<Vec<_>>();
            assert!(a.iter().all(|&x| 55 * n < x && x < 99 * n));
            println!("V depth {k}: {v:?}, preceding means {a:?}/{n}");
            if k >= 9 {
                let s = p[k - 1]
                    .keys()
                    .filter(|w| (0..5).all(|i: usize| (y[i] - w[i]).abs() == 1))
                    .copied()
                    .collect::<Vec<_>>();
                let d = n - 1;
                let b = s
                    .iter()
                    .map(|&w| 110 * d + q(y) - 55 - q(w))
                    .collect::<Vec<_>>();
                assert!(!s.is_empty() && b.iter().all(|&x| 96 * d < x && x < 112 * d));
                println!("S depth {d}: {s:?}, preceding means {b:?}/{d}");
            }
        }
        assert_eq!(
            levels,
            if y == y0 {
                vec![3, 5, 11, 13, 15]
            } else {
                vec![5, 11, 13, 15]
            }
        );
    }
}
