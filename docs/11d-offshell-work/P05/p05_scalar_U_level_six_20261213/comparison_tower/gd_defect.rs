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
fn read(p: &str, col: usize) -> Ch {
    let mut z = Ch::new();
    for l in std::fs::read_to_string(p).unwrap().lines() {
        let t: Vec<i32> = l.split_whitespace().map(|s| s.parse().unwrap()).collect();
        let mut w: W = t[..5].try_into().unwrap();
        plus(&mut z, w, t[col] as i64);
        if w[4] != 0 {
            w[4] *= -1;
            plus(&mut z, w, t[col] as i64)
        }
    }
    z
}
fn main() {
    let mut f = Ch::from([([0; 5], 1)]);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 0 {
            for (w, n) in f.clone() {
                plus(&mut f, sum(w, wt(i)), n)
            }
        }
    }
    let b = prod(&Ch::from([-3, -1, 1, 3].map(|j| ([3, 3, 3, 3, j], 1))), &f);
    let a = read("g_char.txt", 5);
    let x = read("mix_support.txt", 6);
    let mut y = b.clone();
    for (&w, &n) in &a {
        plus(&mut y, w, -n)
    }
    for (&w, &n) in &x {
        plus(&mut y, w, n)
    }
    let mut t = [0; 3];
    for (&w, &m) in &y {
        assert!(m >= 0, "{w:?} {m}");
        for (j, r) in [[4, 0, 0, 0], [2, 2, 2, 0], [3, 1, 1, 1]]
            .iter()
            .enumerate()
        {
            if (r[0] - w[0]) % 2 == 0 && (0..4).all(|i| w[i] >= r[i] && r[i] >= w[i + 1].abs()) {
                if m > 0 {
                    println!("D5 {w:?} residual {m} on {r:?}")
                }
                for (i, v) in [&b, &a, &x].iter().enumerate() {
                    t[i] += v.get(&w).unwrap_or(&0);
                }
                let _ = j;
            }
        }
    }
    println!("B3 kerG X {t:?} defect {}", t[0] - t[1] + t[2]);
}
