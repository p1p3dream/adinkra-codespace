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
fn main() {
    let f = load("one_flip.log");
    let mut n = Ch::new();
    let mut raw = Ch::new();
    for i in 0..32 {
        plus(&mut n, wt(i), 1);
        for j in i..32 {
            plus(&mut n, sum(wt(i), wt(j)), -1);
            for k in j..32 {
                plus(&mut raw, sum(sum(wt(i), wt(j)), wt(k)), 1);
            }
        }
    }
    for k in 0..11 {
        let v = std::array::from_fn(|j| {
            if j == k / 2 {
                if k % 2 == 0 {
                    2
                } else {
                    -2
                }
            } else {
                0
            }
        });
        plus(&mut n, v, 1);
        for i in 0..32 {
            plus(&mut n, sum(wt(i), v), -1);
        }
    }
    plus(&mut n, [0; 5], -1);
    for (&w, &a) in &raw {
        plus(&mut n, w, a);
    }
    assert_eq!(n.values().sum::<i64>(), 5146);
    let y = prod(&f, &n);
    let raw = prod(&f, &raw);
    let mut f0 = Ch::from([([0; 5], 1)]);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 0 {
            for (v, n) in f0.clone() {
                plus(&mut f0, sum(v, wt(i)), n);
            }
        }
    }
    assert_eq!(prod(&Ch::from([([0; 5], 1)]), &f0), f);
    let mut b = Ch::new();
    for j in 0..32 {
        for k in j..32 {
            for h in k..32 {
                plus(&mut b, sum(sum(wt(j), wt(k)), wt(h)), 1);
            }
        }
    }
    let mut v = vec![[0; 5]];
    for i in 0..5 {
        for a in [-2, 2] {
            let mut k = [0; 5];
            k[i] = a;
            v.push(k);
        }
    }
    for (i, &x) in v.iter().enumerate() {
        for &z in &v[..i] {
            let u = sum(x, z);
            for j in 0..32 {
                plus(&mut b, sum(u, wt(j)), -1);
            }
        }
    }
    assert_eq!(b.values().sum::<i64>(), 4224);
    for j in 0..32 {
        for k in j..32 {
            plus(&mut b, sum(wt(j), wt(k)), -1);
        }
        plus(&mut b, wt(j), 1);
    }
    for (i, &x) in v.iter().enumerate() {
        plus(&mut b, x, 1);
        for &z in &v[..i] {
            plus(&mut b, sum(x, z), 1);
        }
    }
    plus(&mut b, [0; 5], -1);
    assert_eq!(b.values().sum::<i64>(), 3793);
    let mut image = prod(&f, &b);
    plus(&mut image, [0; 5], -2);
    for (&w, &d) in &raw {
        let n = y.get(&w).copied().unwrap_or(0);
        let g = image.get(&w).copied().unwrap_or(0);
        assert!(d >= n && n >= g && g >= 0);
        if w[4] >= 0 && n > g {
            println!(
                "{} {} {} {} {} {} {} {} {}",
                w[0],
                w[1],
                w[2],
                w[3],
                w[4],
                n - g,
                0,
                d,
                g
            );
        }
    }
}
