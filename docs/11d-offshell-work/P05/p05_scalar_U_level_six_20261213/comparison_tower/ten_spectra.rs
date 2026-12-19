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
fn num(s: &str) -> Vec<i64> {
    s.split(|x: char| !x.is_ascii_digit() && x != '-')
        .filter(|x| !x.is_empty())
        .map(|x| x.parse().unwrap())
        .collect()
}
fn label(a: &[i64]) -> W {
    std::array::from_fn(|i| a[i] as i32)
}
fn main() {
    let keys: Vec<_> = include_str!("c1_prices.log")
        .lines()
        .filter(|l| l.starts_with("bound "))
        .map(|l| label(&num(l)))
        .collect();
    let mut e = vec![Ch::new(); 17];
    plus(&mut e[0], [0; 5], 1);
    for k in (0..32usize).filter(|i| i.count_ones() % 2 == 1) {
        for j in (1..=16).rev() {
            let (l, r) = e.split_at_mut(j);
            for (&w, &n) in &l[j - 1] {
                plus(&mut r[0], sum(w, wt(k)), n);
            }
        }
    }
    let mut bank = M::<W, Vec<(usize, i32, i64)>>::new();
    for (i, &w) in keys.iter().enumerate() {
        if [0, 1, 3, 7, 8, 9, 27, 28].contains(&i) {
            continue;
        }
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
    for (w, t) in &bank {
        if w[4] < 0 {
            continue;
        }
        let mut z = *w;
        z[4] *= -1;
        for &(i, j, n) in t {
            assert!(bank[&z].binary_search(&(i, -j, n)).is_ok());
        }
        println!("{w:?} {t:?}");
    }
}
