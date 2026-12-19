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
    let mut m = R::new();
    for line in include_str!("ten_need.log").lines() {
        let a = line
            .split(|c: char| !c.is_ascii_digit())
            .filter(|x| !x.is_empty())
            .map(|x| x.parse::<i32>().unwrap())
            .collect::<Vec<_>>();
        m.insert(a[..5].try_into().unwrap(), a[5] as i64);
    }
    let mut last = vec![[0; 5]];
    for k in 1..=11 {
        let mut list = vec![];
        for &w in p[k].keys() {
            if m.get(&w).copied().unwrap_or(0) < 2 {
                continue;
            }
            let prev = last
                .iter()
                .filter(|u| (0..5).all(|i: usize| (u[i] - w[i]).abs() == 1))
                .map(|&v| q(v))
                .collect::<Vec<_>>();
            if prev.len() == 0 {
                continue;
            }
            let n = (k as i32 - 2) * q(w) + 55 * (k as i32);
            let d = k as i32;
            if prev.iter().min().unwrap() * d <= n && n <= prev.iter().max().unwrap() * d {
                list.push(w)
            }
        }
        let n = 55 * k as i32 * 11 - 41 * k as i32 * (k as i32 - 1);
        println!(
            "{k} mean {n}/11: {:?}",
            list.iter()
                .map(|&w| (w.iter().map(ToString::to_string).collect::<String>(), q(w)))
                .collect::<Vec<_>>()
        );
        if k == 6 {
            assert_eq!(list.iter().map(|&w| q(w)).min(), Some(240));
            assert!(n < 240 * 11);
        }
        last = list;
    }
}
