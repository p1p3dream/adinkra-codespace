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

    let a = ledger::get();
    let mut target = Ch::new();
    for i in [
        0, 0, 1, 4, 4, 8, 11, 16, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104,
    ] {
        let mut key = a[i];
        plus(&mut target, key, 1);
        if key[4] != 0 {
            key[4] *= -1;
            plus(&mut target, key, 1);
        }
    }
    let regular = prod(&Ch::from([([0; 5], 1)]), &f);
    let mut delta = target.clone();
    for (&w, &n) in &regular {
        plus(&mut delta, w, -n);
    }
    delta.retain(|_, n| *n != 0);
    println!(
        "packages {}, expected {} diff {:?}",
        target.len(),
        regular.len(),
        delta
    );
    let c = invert(prod(&target, &f));
    let mut y = invert(prod(&regular, &f));
    for (&w, &n) in &c {
        plus(&mut y, w, -n);
    }
    y.retain(|_, n| *n != 0);
    println!("vertex {} types; difference count {}", c.len(), y.len());
    for j in 0..=8 {
        let axis = [2 * j, 0, 0, 0, 0];
        let sp = [2 * j + 1, 1, 1, 1, 1];
        println!(
            "{j} {} {}",
            c.get(&axis).unwrap_or(&0),
            c.get(&sp).unwrap_or(&0)
        );
    }
    for (&w, &n) in &c {
        if w[0] <= 4 {
            println!("{:?} {}", w, n);
        }
    }
    for par in 1..=1 {
        let mut l = Ch::new();
        let masks = (0..32usize)
            .filter(|x| x.count_ones() % 2 == par)
            .collect::<Vec<_>>();
        for x in 0..65536usize {
            let mut u = [0; 5];
            for (i, &k) in masks.iter().enumerate() {
                if x >> i & 1 != 0 {
                    u = sum(u, wt(k));
                }
            }
            plus(&mut l, u, x.count_ones() as i64 - 8);
        }
        for j in 0..=16 {
            let mut a = Ch::new();
            for x in 0usize..65536 {
                if x.count_ones() != j {
                    continue;
                }
                let mut v = [0; 5];
                for (i, &k) in masks.iter().enumerate() {
                    if x >> i & 1 != 0 {
                        v = sum(v, wt(k));
                    }
                }
                plus(&mut a, v, 1);
            }
            let t = prod(&target, &a);
            println!(
                "deg {j} {} {}",
                t.get(&[0; 5]).unwrap_or(&0),
                t.get(&[1; 5]).unwrap_or(&0)
            );
        }
        let tr = prod(&target, &l);
        let a: [i64; 6] = std::array::from_fn(|j| {
            *tr.get(&std::array::from_fn(|i| if i < j { 3 } else { 1 }))
                .unwrap_or(&0)
        });
        let num: i64 = (0..6)
            .map(|j| a[j] * (11 - 2 * j as i64) * if j % 2 == 0 { 1 } else { -1 })
            .sum();
        println!(
            "parity {par} T {a:?} num {num} scalar prediction {}",
            11 * c[&[0; 5]]
        );
    }
}
mod ledger {
    include!("ten_sparse.rs");
    pub fn get() -> Vec<[i32; 5]> {
        data()
            .keys
            .into_iter()
            .map(|w| w.map(|x| x as i32))
            .collect()
    }
}
