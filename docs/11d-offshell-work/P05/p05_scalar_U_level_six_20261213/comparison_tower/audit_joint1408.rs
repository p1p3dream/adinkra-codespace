// No simple-root row basis: evaluate full GL(5) top and one short root.
use std::collections::BTreeMap as M;
fn s(x: u32) -> i64 {
    if x.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn parity(m: u32, i: u8) -> Vec<(u32, i64)> {
    let mut v = vec![];
    let d = 1u32 << i;
    let w = 1u32 << (31 - i);
    if m & d != 0 {
        v.push((m - d, s(m & (d - 1))))
    }
    if m & w == 0 {
        v.push((m + w, s(m & (w - 1)) * s(i as u32 & 10)))
    }
    v
}
fn perm(a: u8, p: &[u8]) -> (u8, i64) {
    let mut z = 0u8;
    let mut sign = 1;
    for (k, &i) in p.iter().enumerate() {
        if a >> i & 1 != 0 {
            for &j in &p[..k] {
                if j > i && a >> j & 1 != 0 {
                    sign = -sign
                }
            }
            z |= 1 << k;
        }
    }
    (z, sign)
}
fn main() {
    let mut bank = M::<[u8; 5], [i64; 2]>::new();
    for i in 0..2 {
        for l in std::fs::read_to_string(format!("row1408_{i}.tsv"))
            .unwrap()
            .lines()
        {
            let a = l
                .split_whitespace()
                .map(|x| x.parse::<i64>().unwrap())
                .collect::<Vec<_>>();
            bank.entry(std::array::from_fn(|j| a[j] as u8)).or_default()[i] = a[5];
        }
    }
    let mut v = vec![];
    for a in 1..5 {
        for b in a + 1..5 {
            let (p, q) = (1 + (1 << a), 1 + (1 << b));
            let mut m = (1u32 << p) | (1u32 << q);
            let mut e = -242;
            for c in 1..5 {
                if c != a && c != b {
                    if c < a {
                        e = -e
                    }
                    if c < b {
                        e = -e
                    }
                }
            }
            for i in 0..32u32 {
                if i.count_ones() >= 3 {
                    e *= s(m >> i);
                    m |= 1 << i;
                }
            }
            v.push(([30 - (1 << a) - (1 << b), 31, 31], m, e));
        }
    }
    for l in include_str!("joint1408.tsv").lines() {
        let a = l.split_whitespace().collect::<Vec<_>>();
        v.push((
            std::array::from_fn(|i| a[i + 1].parse::<u8>().unwrap()),
            u32::from_str_radix(a[4], 16).unwrap(),
            a[0].parse().unwrap(),
        ));
    }
    let mut total = M::<(usize, u32, u8), i64>::new();
    let mut seen = 0;
    let mut before = 0;
    for (idx, &(k, m, r)) in v.iter().enumerate() {
        let mut z = M::new();
        for j in 0..32 {
            for (y, c) in parity(m, j) {
                for i in 0..32 {
                    for (n, d) in parity(y, i) {
                        let mut t = [i, j, k[0], k[1], k[2]];
                        t[1..].sort();
                        *z.entry((t, n)).or_insert(0) += r * c * d;
                    }
                }
            }
        }
        let mut local = M::<(usize, u32, u8), i64>::new();
        for ((t, n), a) in z {
            if a == 0 {
                continue;
            }
            let mut w = [0; 5];
            for i in 0..5 {
                for l in t {
                    w[i] += if l >> i & 1 == 1 { 1 } else { -1 };
                }
            }
            let h = w.iter().sum::<i32>();
            if h > 9 {
                continue;
            }
            assert!(h == 9 || h == 7);
            for root in 0..6u8 {
                if (root == 5) != (h == 9) {
                    continue;
                }
                let mut u = w;
                if root < 5 {
                    u[root as usize] += 2
                }
                if u.iter().any(|&x| x != 1 && x != 3) {
                    continue;
                }
                let mut p = [0, 1, 2, 3, 4];
                p.sort_by_key(|&x| -u[x as usize]);
                let id = 6 * (p[0] as usize * 5 + p[1] as usize) + root as usize;
                for j in 0..if root == 5 { 1 } else { 5 } {
                    let mut y = t;
                    let mut f = a;
                    if root != 5 {
                        if t[j] >> root & 1 == 1 {
                            continue;
                        }
                        f *= s((t[j] as u32) >> (root + 1));
                        y[j] |= 1 << root;
                    }
                    for l in &mut y {
                        let (x, g) = perm(*l, &p);
                        f *= g;
                        *l = x;
                    }
                    y[1..].sort();
                    if let Some(co) = bank.get(&y) {
                        for q in 0..2 {
                            *local.entry((id, n, q)).or_default() += f * co[q as usize];
                        }
                    }
                }
            }
        }
        local.retain(|_, a| *a != 0);
        assert!(!local.is_empty());
        seen += 1;
        for (k, y) in local {
            *total.entry(k).or_default() += y;
        }
        total.retain(|_, y| *y != 0);
        if idx == 5 {
            before = total.len();
            assert!(before > 0);
            assert!(total.keys().all(|x| x.2 == 0));
        }
    }
    assert_eq!(seen, 42);
    assert!(total.is_empty());
    println!("opposite parity ray; 10 permutation tops and 50 direct short raises per anchor; {before} entries before correction; 42 individual omissions detected; both residuals empty");
}
