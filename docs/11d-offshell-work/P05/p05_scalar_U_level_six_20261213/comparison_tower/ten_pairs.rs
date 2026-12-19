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
fn back(x: W, c: &mut Ch, a: i64, j: usize, v: &mut W) {
    if j == 5 {
        plus(c, *v, -a);
        return;
    }
    for i in (if j < 4 { x[j + 1] } else { -x[4] }..=x[j]).step_by(2) {
        v[j] = i;
        back(x, c, a, j + 1, v)
    }
}
fn invert(mut c: Ch) -> Ch {
    let mut r = Ch::new();
    while let Some((&u, &n)) = c.last_key_value() {
        if n == 0 {
            c.remove(&u);
            continue;
        }
        assert!(u[4] >= 0);
        r.insert(u, n);
        back(u, &mut c, n, 0, &mut [0; 5]);
    }
    r
}
fn main() {
    let mut f = Ch::new();
    let masks = (0..32usize)
        .filter(|x| x.count_ones() % 2 == 1)
        .collect::<Vec<_>>();
    for x in 0..65536usize {
        let mut u = [0; 5];
        for (i, &k) in masks.iter().enumerate() {
            if x >> i & 1 == 1 {
                u = sum(u, wt(k));
            }
        }
        plus(&mut f, u, 1);
    }
    let mut rows = M::<W, [i64; 11]>::new();
    for (i, v) in [
        [0; 5],
        [2, 0, 0, 0, 0],
        [1; 5],
        [2, 2, 0, 0, 0],
        [4, 0, 0, 0, 0],
        [2, 2, 2, 0, 0],
        [2, 2, 2, 2, 0],
        [6, 0, 0, 0, 0],
        [2; 5],
        [3, 1, 1, 1, 1],
        [4, 2, 0, 0, 0],
    ]
    .into_iter()
    .enumerate()
    {
        let mut s = Ch::from([(v, 1)]);
        if v[4] > 0 {
            let mut u = v;
            u[4] *= -1;
            s.insert(u, 1);
        }
        let c = invert(prod(&s, &f));
        for (u, n) in c {
            rows.entry(u).or_default()[i] = n;
        }
    }
    for (d, a) in [(165, 0), (176, 1), (330, 0), (341, 1), (352, 2)] {
        let n = if d < 300 { 1 } else { 2 };
        let counts = [
            [0; 5],
            [1; 5],
            [2, 2, 2, 0, 0],
            [2, 2, 2, 2, 0],
            [3, 3, 1, 1, 1],
        ]
        .map(|w| {
            let b = rows[&w];
            a * (b[0] + b[1]) + n * (b[3] + b[5])
        });
        println!("{d} scalar S 165 330 1408 {counts:?}");
    }
    for (k, c) in [(3, 135), (5, 195), (11, 195), (13, 135)] {
        let b = k * (k - 1);
        let a = 110 * b + 2 * (c - 55 * k);
        assert!(96 * b < a && a < 112 * b);
        println!("k {k} pair mean {a}/{b}");
    }
}
