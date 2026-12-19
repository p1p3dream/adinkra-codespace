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
    let a = [3, 3, 1, 1, 1];
    let b = [3; 5];
    let s = [1; 5];
    assert_eq!(p[3], R::from([(a, 1), ([3, 3, 3, 1, 1], 1)]));
    assert_eq!((q(s), q(a), q([3, 3, 3, 1, 1]), q(b)), (55, 135, 163, 195));
    for (u, k) in [(a, 13), (b, 11)] {
        let occ = (10..=16)
            .filter(|&j| p[j].contains_key(&u))
            .collect::<Vec<_>>();
        assert_eq!(occ, [k]);
        assert_eq!(p[k][&u], 1);
        let d = (k * (k - 1)) as i32;
        let n = 165 * d + 6 * (q(u) - 55 * k as i32);
        assert!(135 * d < n && n < 163 * d);
        println!("{u:?} k={k} triple average {n}/{d} needs both; antisymmetric triple-only control rejected");
    }
    let mut y = R::new();
    for mask in 0..32 {
        let u: W = std::array::from_fn(|j| 4 - 2 * ((mask >> j) & 1));
        if u.windows(2).all(|x| x[0] >= x[1]) && p[10].contains_key(&u) {
            y.insert(u, q(u) as i64);
        }
    }
    assert_eq!(y, R::from([([4, 4, 2, 2, 2], 208), ([4, 4, 4, 2, 2], 240)]));
    let n = 11 * 55 + 9 * q(b);
    assert!(n > 208 * 11 && n < 240 * 11);
    println!("ten-letter options {y:?}, average {n}/11");
    assert_eq!(37752 + 17160, 8 * 4224 + 128 * 165);
    assert_ne!((54912 - 42240) % 220, 0);
    println!(
        "required 54912 against <=54912; equality residue {} != 0",
        (54912 - 42240) % 220
    );
}
