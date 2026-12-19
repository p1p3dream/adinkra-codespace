use std::collections::BTreeMap as M;
type W = [i32; 5];
fn load(f: &str) -> M<W, i64> {
    let mut m = M::new();
    for l in std::fs::read_to_string(f).unwrap().lines() {
        if !l.contains("dim=") {
            continue;
        }
        let s = l.split('[').nth(1).unwrap().split(']').next().unwrap();
        let w = s
            .split(", ")
            .map(|v| v.parse().unwrap())
            .collect::<Vec<i32>>()
            .try_into()
            .unwrap();
        let n = if l.contains("mult=") {
            l.split("mult=").nth(1).unwrap().parse().unwrap()
        } else {
            1
        };
        *m.entry(w).or_insert(0) += n;
    }
    m
}
fn sort(mut v: W, b: bool) -> (W, i64) {
    let mut f = 1;
    let mut m = 1;
    for i in 0..5 {
        if v[i] < 0 {
            m = -m;
            v[i] = -v[i]
        }
        if b && v[i] == 0 {
            return (v, 0);
        }
        for j in 0..i {
            if v[j] == v[i] {
                return (v, 0);
            }
            if v[j] < v[i] {
                f = -f
            }
        }
    }
    v.sort();
    v.reverse();
    if b {
        f *= m
    } else {
        v[4] *= m as i32
    }
    (v, f)
}
type Ch = M<W, i64>;
fn plus(c: &mut Ch, w: W, n: i64) {
    *c.entry(w).or_default() += n;
}
fn wt(i: usize) -> W {
    std::array::from_fn(|j| if i >> j & 1 == 0 { -1 } else { 1 })
}
fn sum(a: W, b: W) -> W {
    std::array::from_fn(|j| a[j] + b[j])
}
fn prod(f: &Ch, y: &Ch) -> Ch {
    let rho = [8, 6, 4, 2, 0];
    let mut c = Ch::new();
    for (&v, &a) in f {
        for (&w, &b) in y {
            let (u, t) = sort(sum(sum(v, rho), w), false);
            if t != 0 {
                plus(&mut c, std::array::from_fn(|i| u[i] - rho[i]), t * a * b);
            }
        }
    }
    c.retain(|_, v| *v != 0);
    c
}
fn dim(x: W) -> i64 {
    let d = |x: W| {
        let mut n = 1i128;
        for i in 0..5 {
            for j in 0..i {
                n *= i128::from(x[j] * x[j] - x[i] * x[i]);
            }
        }
        n
    };
    let r = [8, 6, 4, 2, 0];
    let a = d(sum(x, r));
    let b = d(r);
    assert_eq!(a % b, 0);
    (a / b).try_into().unwrap()
}
fn num(l: &str) -> Vec<i64> {
    l.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|s| !s.is_empty())
        .map(|s| s.parse().unwrap())
        .collect()
}
fn inverse(x: &Ch) -> Ch {
    let mut v = Ch::new();
    for (&w, &n) in x {
        if w[4] < 0 {
            continue;
        }
        for b in 0..32u32 {
            let k = std::array::from_fn(|i| w[i] - 2 * ((b >> i) & 1) as i32);
            if k[4] >= 0 && k.windows(2).all(|a| a[0] >= a[1]) {
                plus(&mut v, k, n * (-1i64).pow(b.count_ones()));
            }
        }
    }
    v
}
fn run(
    mask: usize,
    rows: &[(W, i64, i64, i64)],
    total: &Ch,
    cc: &[Ch],
    prices: &Ch,
) -> Option<i64> {
    let mut bill = Ch::new();
    let mut result = 0;
    for &(w, sign, rhs, c) in rows {
        let cap = total.get(&w).copied().unwrap_or(0);
        let have = (0..9)
            .filter(|i| mask >> i & 1 == 1)
            .map(|i| cc[i].get(&w).copied().unwrap_or(0))
            .sum::<i64>();
        let s = if sign == 0 {
            if have < 0 {
                1
            } else {
                -1
            }
        } else {
            sign
        };
        if s.abs() != 1 || c < 0 || rhs != if s > 0 { -have } else { have - cap } {
            return None;
        }
        result += c * rhs;
        for b in 0..32u32 {
            let z = std::array::from_fn(|i| w[i] + 2 * ((b >> i) & 1) as i32);
            if z.windows(2).all(|a| a[0] >= a[1]) {
                plus(&mut bill, z, c * s * (-1i64).pow(b.count_ones()));
            }
        }
    }
    if prices
        .iter()
        .any(|(k, &price)| bill.get(k).copied().unwrap_or(0) > price)
    {
        return None;
    }
    Some(result)
}
fn main() {
    let read = |p: &str| std::fs::read_to_string(p).unwrap();
    let mut s = vec![Ch::new(); 9];
    let mut f = Ch::new();
    for l in read("one_flip.log").lines().filter(|l| l.starts_with("d=")) {
        let a = num(l);
        let i = a[0] as usize;
        let w = std::array::from_fn(|j| a[j + 1] as i32);
        assert_eq!(dim(w), a[6]);
        plus(&mut s[i.min(16 - i)], w, 1);
    }
    f.insert([0; 5], 1);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 1 {
            for (w, m) in f.clone() {
                plus(&mut f, sum(w, wt(i)), m)
            }
        }
    }
    let mut full = Ch::new();
    let mut cc = vec![];
    for x in s {
        let y = prod(&x, &f);
        for (&w, &n) in &y {
            assert!(n > 0);
            plus(&mut full, w, n);
        }
        cc.push(inverse(&y))
    }
    assert_eq!(full.iter().map(|(&w, &n)| n * dim(w)).sum::<i64>(), 1 << 32);
    let mut prices = Ch::new();
    for (&w, &n) in &full {
        if w[4] < 0 {
            continue;
        }
        let mut z = w;
        z[4] *= -1;
        assert_eq!(full[&z], n);
        let p = dim(w) * if w == z { 1 } else { 2 };
        if p < 29062 {
            prices.insert(w, p);
        }
    }
    assert_eq!(prices.len(), 55);
    let total = inverse(&full);
    assert!(total.values().all(|&v| v >= 0));
    let mut found = M::new();
    for l in read("fibre510.log")
        .lines()
        .filter(|l| l.starts_with("mask "))
    {
        let a = num(l);
        let m = a[0] as usize;
        let r = a[2..]
            .chunks_exact(7)
            .map(|t| (std::array::from_fn(|i| t[i] as i32), 0, t[5], t[6]))
            .collect::<Vec<_>>();
        assert_eq!(run(m, &r, &total, &cc, &prices), Some(a[1]));
        assert!(found.insert(m, a[1]).is_none());
    }
    let mut rows = vec![];
    for l in read("fibre3.log").lines() {
        if l.starts_with("cut ") {
            let a = num(l);
            rows.push((std::array::from_fn(|i| a[i] as i32), a[5], a[6], a[7]));
        }
        if l.starts_with("mask ") {
            let a = num(l);
            let m = a[0] as usize;
            assert_eq!(a[2], 1);
            assert_eq!(run(m, &rows, &total, &cc, &prices), Some(a[1]));
            assert!(found.insert(m, a[1]).unwrap() < 29062);
            if m == 2 {
                let mut q = rows.clone();
                let r = q.iter_mut().find(|r| r.2 == 1).unwrap();
                r.1 *= -1;
                assert_eq!(run(m, &q, &total, &cc, &prices), None);
                let mut q = rows.clone();
                q.retain(|r| r.2 != 0);
                assert_eq!(run(m, &q, &total, &cc, &prices), None);
                println!("mask 2 rejected reversed sign and missing zero-rhs cuts");
            }
            rows.clear();
            println!("mask {m} conditional certificate {}", a[1]);
        }
    }
    assert_eq!(found.len(), 510);
    for i in 1..511 {
        assert!(found[&i] >= 29062);
    }
    println!("all 510 strict tests rule out excess < 29062; no assertion of attainment");
}
