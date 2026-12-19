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
    let mut sets = vec![(0i64, [0i64; 11])];
    for (i, c) in [1, 10, 32, 45, 54, 120, 210, 210, 252, 288, 320]
        .into_iter()
        .enumerate()
        .rev()
    {
        let mut next = vec![];
        for (d, a) in sets {
            for j in 0..=(330 - d) / c {
                let mut b = a;
                b[i] = j;
                next.push((d + j * c, b))
            }
        }
        sets = next;
    }
    let mut dims = vec![];
    for (d, a) in sets {
        let price = |w: &[i64; 11]| (0..11).map(|i| a[i] * w[i]).sum::<i64>();
        if d == 0 || rows.values().any(|r| price(r) < 0) {
            continue;
        }
        let b = [
            [0; 5],
            [2, 0, 0, 0, 0],
            [3, 1, 1, 1, 1],
            [1; 5],
            [3, 3, 1, 1, 1],
            [3; 5],
            [4; 5],
            [4, 4, 2, 2, 2],
        ]
        .map(|w| price(&rows[&w]));
        dims.push((d, a, b));
    }
    dims.sort();
    let mut left = vec![];
    for (d, a, b) in dims {
        println!("D {d} {a:?} => {b:?}");
        if b[4] + b[5] > 0 && b[1] <= b[2] && b[0] <= b[3] {
            left.push(d);
        }
    }
    eprintln!("head vector scalar survivors {left:?}");
    assert_eq!(left, [165, 176, 275, 285, 296, 320, 321, 330]);
}
