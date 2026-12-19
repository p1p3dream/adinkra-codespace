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
    let masks: Vec<_> = (0..32usize).filter(|x| x.count_ones() % 2 == 1).collect();
    let mut f = vec![Ch::new(); 17];
    for m in 0..65536usize {
        let mut w = [0; 5];
        for (i, &x) in masks.iter().enumerate() {
            if m >> i & 1 == 1 {
                w = sum(w, wt(x));
            }
        }
        plus(&mut f[m.count_ones() as usize], w, 1);
    }
    let y = Ch::from([
        ([0; 5], 1),
        ([2, 0, 0, 0, 0], 1),
        ([2, 2, 0, 0, 0], 2),
        ([2, 2, 2, 0, 0], 1),
        ([3, 1, 1, 1, 1], 1),
        ([3, 1, 1, 1, -1], 1),
    ]);
    let mut by = M::<W, [i64; 17]>::new();
    let mut ch = Ch::new();
    for (j, a) in f.iter().enumerate() {
        for (w, n) in prod(&y, a) {
            by.entry(w).or_default()[j] = n;
            plus(&mut ch, w, n);
        }
    }
    let b = invert(ch);
    for (w, n) in &b {
        eprintln!("{w:?} {n}");
    }
    for (w, a) in &by {
        let mut pre = Ch::new();
        for (&u, &n) in &b {
            let mut t = Ch::new();
            back(u, &mut t, -n, 0, &mut [0; 5]);
            if t.contains_key(w) {
                pre.insert(u, n);
            }
        }
        println!(
            "{} {:?} {:?}",
            w.iter().map(ToString::to_string).collect::<String>(),
            a.iter()
                .enumerate()
                .filter(|(_, n)| **n > 0)
                .map(|(i, &n)| (i as i32 - 8, n))
                .collect::<Vec<_>>(),
            pre.iter()
                .map(|(u, n)| (u.iter().map(ToString::to_string).collect::<String>(), n))
                .collect::<Vec<_>>()
        );
    }
}
