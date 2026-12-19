fn d5(w: &[i64]) -> i128 {
    let mut a = 1i128;
    let mut b = 1i128;
    let rho = [8i128, 6, 4, 2, 0];
    for i in 0..5 {
        for j in i + 1..5 {
            let x = rho[i] + w[i] as i128;
            let y = rho[j] + w[j] as i128;
            a *= x * x - y * y;
            b *= rho[i] * rho[i] - rho[j] * rho[j];
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
fn read(row: &str) -> Vec<i64> {
    row.replace(['[', ']', ','], "")
        .split_whitespace()
        .filter_map(|x| x.parse().ok())
        .collect()
}
use std::collections::{BTreeMap as M, BTreeSet as Set};
type W = [i64; 5];
type U = [i64; 4];
fn txt(s: &str) -> String {
    std::fs::read_to_string(s).unwrap()
}
fn plus(a: U, b: U) -> U {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: U, b: U) -> U {
    std::array::from_fn(|i| a[i] - b[i])
}
fn mul(a: W, b: W) -> i64 {
    (0..5).map(|i| a[i] * b[i]).sum()
}
fn dominant(mut w: W) -> W {
    let s = if w.iter().filter(|&&x| x < 0).count() % 2 == 0 {
        1
    } else {
        -1
    };
    w = w.map(i64::abs);
    w.sort();
    w.reverse();
    w[4] *= s;
    w
}
fn lower(x: W, y: W) -> bool {
    let mut t = 0;
    for i in 0..4 {
        t += y[i] - x[i];
        if t < 0 || t % 2 != 0 {
            return false;
        }
    }
    t >= (y[4] - x[4]).abs() && (t + y[4] - x[4]) % 4 == 0
}
fn mult(x: W, y: W, z: &mut M<W, i64>) -> i64 {
    if !lower(x, y) {
        return 0;
    }
    if x == y {
        return 1;
    }
    if let Some(&n) = z.get(&x) {
        return n;
    }
    let rho = [8, 6, 4, 2, 0];
    let d = mul(y, y) - mul(x, x) + 2 * (mul(y, rho) - mul(x, rho));
    assert!(d > 0);
    let mut t = 0;
    for i in 0..5 {
        for j in 0..i {
            for b in [-2, 2] {
                let mut v = x;
                while v[j] + 2 <= y[0] {
                    v[i] += b;
                    v[j] += 2;
                    t += 2 * (b * v[i] + 2 * v[j]) * mult(dominant(v), y, z);
                }
            }
        }
    }
    assert_eq!(t % d, 0);
    assert!(t >= 0);
    z.insert(x, t / d);
    t / d
}
fn all(v: &mut W, i: usize, y: W, z: &mut M<W, i64>, u: &mut M<W, i64>) {
    if i == 5 {
        let t = mult(*v, y, z);
        if t > 0 {
            u.insert(*v, t);
        }
        return;
    }
    let m = if i == 0 { y[0] } else { v[i - 1] };
    for a in (if i == 4 { -m } else { m % 2 }..=m).step_by(2) {
        v[i] = a;
        all(v, i + 1, y, z, u);
    }
}
fn orbit(w: W, i: usize, a: &mut Set<W>) {
    if i == 5 {
        a.insert(w);
        return;
    }
    for j in i..5 {
        let mut t = w;
        t.swap(i, j);
        orbit(t, i + 1, a);
        if i < 4 {
            t[i] *= -1;
            t[4] *= -1;
            orbit(t, i + 1, a)
        }
    }
}
fn main() {
    let mut groups = M::<W, i64>::new();
    for l in txt("mix_support.txt").lines() {
        let a = read(l);
        if a[6] > 0 {
            groups.insert(a[..5].try_into().unwrap(), a[6]);
        }
    }
    let mut todo = groups.clone();
    for l in txt("gd_kernel.log")
        .lines()
        .filter(|s| s.starts_with("exact "))
    {
        let a = read(l);
        let w: W = a[..5].try_into().unwrap();
        assert_eq!(todo.remove(&w), Some(a[7]));
    }
    assert_eq!(todo, M::from([([11, 3, 1, 1, 1], 1)]));
    assert!(txt("last63.log").contains("exact [11, 3, 1, 1, 1] raw 1 rank 0 of 1"));
    let mut decomp = M::new();
    let mut total = 0;
    for (v, n) in groups {
        for t in 0..if v[4] > 0 { 2 } else { 1 } {
            let mut y = v;
            if t == 1 {
                y[4] *= -1
            }
            let mut u = M::new();
            all(&mut [0; 5], 0, y, &mut M::new(), &mut u);
            let mut s = 0;
            for (&w, &k) in &u {
                *decomp.entry(w).or_insert(0i64) += n * k;
                let mut a = Set::new();
                orbit(w, 0, &mut a);
                s += k * a.len() as i64;
            }
            assert_eq!(s as i128, d5(&y));
            total += n * s;
        }
    }
    assert_eq!(total, 12912594);
    let mut x = M::<U, i64>::new();
    for (w, n) in decomp {
        let mut a = Set::new();
        orbit(w, 0, &mut a);
        for y in a {
            let z: U = y[..4].try_into().unwrap();
            *x.entry(z).or_default() += n;
        }
    }
    assert_eq!(x.values().sum::<i64>(), total);
    println!("X={total} weight slots {}", x.len());
    let mut f = M::from([([0; 4], 1i64)]);
    for m in 0usize..32 {
        if m.count_ones() % 2 == 0 {
            for (mut w, t) in f.clone() {
                for i in 0..4 {
                    w[i] += if m >> i & 1 == 1 { 1 } else { -1 };
                }
                *f.entry(w).or_default() += t;
            }
        }
    }
    let mut e = M::new();
    for (&w, &n) in &f {
        for (&v, &m) in &f {
            *e.entry(plus(w, v)).or_insert(0i64) += n * m;
        }
    }
    assert_eq!(e.values().sum::<i64>(), 1 << 32);
    let mut v = vec![[0; 4]; 3];
    for i in 0..4 {
        for j in [-2, 2] {
            let mut a = [0; 4];
            a[i] = j;
            v.push(a);
        }
    }
    let mut slices = M::new();
    for l in txt("gd_slices.log").lines().filter(|l| l.starts_with("n=")) {
        let a = read(&l.replace(['=', '/'], " "));
        assert_eq!(a[0], slices.len() as i64);
        assert_eq!(a[8], a[9]);
        assert!(a[10].max(a[11]).max(a[7]) < 15000000);
        slices.insert(a[0], (a[1..5].to_vec(), a[5], a[8]));
    }
    let mut done = 0;
    for (i, l) in txt("gd_prices.log").lines().skip(1).enumerate() {
        let a = read(l);
        let w: U = a[2..6].try_into().unwrap();
        let mut r = a[0];
        for (j, &y) in v.iter().enumerate() {
            for &z in &v[..j] {
                r -= e.get(&sub(w, plus(y, z))).copied().unwrap_or(0);
            }
        }
        let t = f
            .iter()
            .map(|(&v, &m)| m * x.get(&sub(w, v)).copied().unwrap_or(0))
            .sum::<i64>();
        r -= t;
        assert!(r >= 0);
        println!("position {i} {w:?} rank {r} Xpart {t}");
        if let Some((p, b, c)) = slices.remove(&(i as i64)) {
            assert_eq!((&p[..], b), (&w[..], a[0]));
            assert_eq!(r, c);
            done += 1;
        }
    }
    assert!(slices.is_empty());
    assert_eq!(done, 63);
    println!("matched {done}");
}
