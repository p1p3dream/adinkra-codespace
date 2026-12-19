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
    // Compute which irreducible X packages can pair with exterior^j(16) by
    // explicit Weyl alternation on the opposite half.
    let masks: Vec<_> = (0..32usize).filter(|x| x.count_ones() % 2 == 0).collect();
    let mut e = vec![Ch::new(); 17];
    plus(&mut e[0], [0; 5], 1);
    for k in masks {
        for i in (1..=16).rev() {
            let (l, r) = e.split_at_mut(i);
            for (&w, &n) in &l[i - 1] {
                plus(&mut r[0], sum(w, wt(k)), n);
            }
        }
    }
    let pk = [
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
        [8, 0, 0, 0, 0],
    ];
    let mut hits = vec![];
    for (j, f) in e.iter().enumerate() {
        let c = prod(&Ch::from([([0; 5], 1)]), f);
        for (&mut_w, &n) in &c {
            let mut w = mut_w;
            w[4] = w[4].abs();
            if let Some(k) = pk.iter().position(|&v| v == w) {
                hits.push((j as i32 - 8, k, n));
            }
        }
    }
    println!("(eigenvalue, package, multiplicity) {hits:?}");
    for line in include_str!("ten_band.log").lines().skip(2) {
        let d = line
            .split_whitespace()
            .next()
            .unwrap()
            .parse::<i32>()
            .unwrap();
        if d > 497 {
            break;
        }
        let a: Vec<_> = line
            .split('[')
            .nth(1)
            .unwrap()
            .split(']')
            .next()
            .unwrap()
            .split(", ")
            .map(|x| x.parse::<i64>().unwrap())
            .collect();
        let mut l = vec![];
        for &(x, k, n) in &hits {
            for _ in 0..n * a[k] {
                l.push(x);
            }
        }
        println!("{d} {l:?}");
        if [440, 450, 485, 486, 492, 495].contains(&d) {
            assert!(!l.contains(&0));
        }
        if d == 495 {
            assert!(l.iter().all(|x| x.abs() == 6));
        }
    }
}
