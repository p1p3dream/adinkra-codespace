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
    let mut f0 = Ch::from([([0; 5], 1)]);
    for i in 0usize..32 {
        if i.count_ones() % 2 == 0 {
            for (v, n) in f0.clone() {
                plus(&mut f0, sum(v, wt(i)), n);
            }
        }
    }
    assert_eq!(prod(&Ch::from([([0; 5], 1)]), &f0), f);
    let alt = prod(&Ch::from([([6; 5], 1), ([6, 6, 6, 6, -6], 1)]), &f0);
    for (w, n) in &alt {
        if w[..4].iter().sum::<i32>() == 36 && w[4] >= 0 {
            println!("{w:?} {n}")
        }
    }
    for (mut k, n) in alt.clone() {
        if k[4] >= 2 && k.iter().sum::<i32>() >= 42 {
            let v = k;
            k[4] -= 2;
            println!("{v:?} {n} vs {k:?} {}", alt.get(&k).unwrap_or(&0))
        }
    }
}
