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
fn main() {
    let mut e = vec![Ch::new(); 17];
    for m in 0..65536usize {
        let mut u = [0; 5];
        let mut q = m;
        for x in (0..32usize).filter(|v| v.count_ones() % 2 == 1) {
            if q & 1 == 1 {
                u = sum(u, wt(x));
            }
            q >>= 1;
        }
        plus(&mut e[m.count_ones() as usize], u, 1);
    }
    let mut bank = M::<W, Vec<(usize, i32, i64)>>::new();
    for (i, w) in [
        (0, [0; 5]),
        (1, [1; 5]),
        (3, [2, 2, 0, 0, 0]),
        (7, [3, 1, 1, 1, 1]),
        (8, [3, 3, 1, 1, 1]),
        (9, [3, 3, 3, 1, 1]),
        (27, [5, 1, 1, 1, 1]),
        (28, [5, 3, 1, 1, 1]),
    ] {
        let mut a = Ch::from([(w, 1)]);
        let mut z = w;
        z[4] *= -1;
        a.insert(z, 1);
        for (j, v) in e.iter().enumerate() {
            for (u, n) in prod(&a, v) {
                assert!(n > 0);
                bank.entry(u).or_default().push((i, j as i32 - 8, n));
            }
        }
    }
    for (&w, t) in &bank {
        if w[4] < 0 {
            continue;
        }
        let mut z = w;
        z[4] *= -1;
        for &(i, j, n) in t {
            assert!(bank[&z].contains(&(i, -j, n)));
        }
        println!("{w:?} {t:?}");
    }
}
