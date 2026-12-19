use std::collections::BTreeMap as M;
type W = [i32; 5];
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
type L = [i32; 4];
type Ct = M<L, i64>;
fn read(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit())
        .filter_map(|x| x.parse().ok())
        .collect()
}
fn load(s: &str) -> String {
    std::fs::read_to_string(s).unwrap()
}
fn restrict(c: &Ch) -> Ct {
    let mut z = Ct::new();
    for (&[a, b, h, d, e], &t) in c {
        for i in (b..=a).step_by(2) {
            for j in (h..=b).step_by(2) {
                for k in (d..=h).step_by(2) {
                    for l in (e.abs()..=d).step_by(2) {
                        if i >= 9 {
                            *z.entry([i, j, k, l]).or_default() += t
                        }
                    }
                }
            }
        }
    }
    let mut r = Ct::new();
    for ([a, b, h, d], t) in z {
        for i in (b..=a).step_by(2) {
            for j in (h..=b).step_by(2) {
                for k in (d..=h).step_by(2) {
                    for l in (-d..=d).step_by(2) {
                        if i >= 9 {
                            *r.entry([i, j, k, l]).or_default() += t
                        }
                    }
                }
            }
        }
    }
    r.retain(|_, n| *n != 0);
    r
}
fn alt(w: L) -> Vec<(L, i64)> {
    fn rec(w: L, i: usize, s: i64, out: &mut Vec<(L, i64)>) {
        if i == 4 {
            out.push((w, s));
            return;
        }
        for j in i..4 {
            let mut a = w;
            a.swap(i, j);
            let t = if i == j { s } else { -s };
            rec(a, i + 1, t, out);
            if i < 3 {
                a[i] *= -1;
                a[3] *= -1;
                rec(a, i + 1, t, out)
            }
        }
    }
    let mut r = vec![];
    rec(w, 0, 1, &mut r);
    r
}
fn invert(z: &Ct) -> Ct {
    let r = [6, 4, 2, 0];
    let mut num = Ct::new();
    for (&w, &n) in z {
        for (a, t) in alt(std::array::from_fn(|j| w[j] + r[j])) {
            if a[0] >= 15 {
                *num.entry(std::array::from_fn(|i| a[i] - r[i])).or_default() += n * t
            }
        }
    }
    // geometric series for each positive root, truncating at the largest possible weight box via
    // the dominant-coefficient triangular identity instead of expanding infinite series
    let den = alt(r);
    let mut raw = Ct::new();
    for a in (9..=19).rev() {
        for b in (0..=a).rev().filter(|b| (a - b) % 2 == 0) {
            for c in (0..=b).rev().filter(|c| (a - c) % 2 == 0) {
                for d in (0..=c).rev().filter(|d| (a - d) % 2 == 0) {
                    let w = [a, b, c, d];
                    let mut n = *num.get(&w).unwrap_or(&0);
                    for &(u, t) in &den {
                        if u == r {
                            continue;
                        }
                        let mut p: L = std::array::from_fn(|i| (w[i] + r[i] - u[i]).abs());
                        p.sort();
                        p.reverse();
                        assert!(p > w);
                        n -= t * raw.get(&p).copied().unwrap_or(0);
                    }
                    if n != 0 {
                        assert!(n > 0);
                        raw.insert(w, n);
                    }
                }
            }
        }
    }
    raw
}
fn main() {
    let mut x = Ch::new();
    let mut n = 0;
    for l in load("gd_kernel.log")
        .lines()
        .filter(|l| l.starts_with("exact "))
    {
        let a = read(l);
        let w: W = std::array::from_fn(|j| a[j] as i32);
        assert_eq!(
            a[6] + a[7],
            read(
                load("g_char.txt")
                    .lines()
                    .find(|t| read(t)[..5] == a[..5])
                    .unwrap()
            )[5] + read(
                load("g_char.txt")
                    .lines()
                    .find(|t| read(t)[..5] == a[..5])
                    .unwrap()
            )[8]
        );
        assert!(x.insert(w, a[7]).is_none());
        n += 1
    }
    assert_eq!(n, 78);
    x.insert([11, 3, 1, 1, 1], 1);
    for (mut w, m) in x.clone() {
        w[4] *= -1;
        x.insert(w, m);
    }
    let mut f = Ch::from([([0; 5], 1)]);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 1 {
            for (w, m) in f.clone() {
                plus(&mut f, sum(w, wt(i)), m)
            }
        }
    }
    let fx = prod(&x, &f);
    let mut u = fx.clone();
    let mut b5 = Ch::new();
    while let Some((&k, &n)) = u.last_key_value() {
        if n == 0 {
            u.remove(&k);
            continue;
        }
        assert!(k[4] >= 0);
        b5.insert(k, n);
        for a in (k[1]..=k[0]).step_by(2) {
            for b in (k[2]..=k[1]).step_by(2) {
                for c in (k[3]..=k[2]).step_by(2) {
                    for d in (k[4]..=k[3]).step_by(2) {
                        for e in (-k[4]..=k[4]).step_by(2) {
                            plus(&mut u, [a, b, c, d, e], -n);
                        }
                    }
                }
            }
        }
    }
    for k in [[0; 5], [1; 5], [2, 2, 0, 0, 0]] {
        plus(&mut b5, k, 1)
    }
    assert!(b5.values().all(|&n| n >= 0));
    println!(
        "B5 nonnegative {} nonzero {} scalars {} spinors {}",
        b5.len(),
        b5.values().filter(|&&k| k > 0).count(),
        b5[&[0; 5]],
        b5[&[1; 5]]
    );
    let exterior = |v: Ch| prod(&prod(&v, &f), &f);
    let mut b = Ch::new();
    for i in [1, 3] {
        for j in [-1, 1] {
            plus(&mut b, [3, i, 1, 1, j], 1)
        }
    }
    let src = exterior(b);
    let rel = exterior(Ch::from([([2, 2, 0, 0, 0], 1), ([2, 0, 0, 0, 0], 1)]));
    let mut im = src.clone();
    for (w, n) in rel.into_iter().chain(fx.into_iter()) {
        plus(&mut im, w, -n)
    }
    let a = invert(&restrict(&src));
    let mut r = invert(&restrict(&im));
    let mut k = 0;
    for l in load("gd_join.log")
        .lines()
        .filter(|l| l.starts_with("position "))
    {
        let v = read(l);
        let w: L = std::array::from_fn(|i| v[i + 1] as i32);
        assert_eq!(v[0], k);
        assert_eq!(r.remove(&w).unwrap_or(0), v[5]);
        k += 1;
    }
    println!("joined {k} high slices, remaining {r:?}");
    assert_eq!(k, 254);
    let mut count = 0;
    for l in a.keys().filter(|w| w[0] > 16) {
        let n = r.remove(l).unwrap_or(0);
        println!("{l:?} input {} rank {n}", a[l]);
        count += 1
    }
    assert!(r.is_empty());
    println!("extra {count}");
}
