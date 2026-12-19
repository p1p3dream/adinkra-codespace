use std::collections::BTreeMap as M;
type W = [i32; 5];
fn norm(mut w: W) -> (W, i64) {
    let mut s = 1;
    for a in &mut w {
        if *a == 0 {
            return (w, 0);
        }
        if *a < 0 {
            *a = -*a;
            s = -s;
        }
    }
    for i in 0..5 {
        for j in i + 1..5 {
            if w[i] == w[j] {
                return (w, 0);
            }
            if w[i] < w[j] {
                s = -s;
                w.swap(i, j)
            }
        }
    }
    (w, s)
}
fn main() {
    let mut tab = vec![M::new(); 9];
    tab[0].insert([0; 5], 1i64);
    for x in 0..32 {
        for i in (1..=8).rev() {
            let (u, b) = tab.split_at_mut(i);
            for (w, &n) in &u[i - 1] {
                let k: W = std::array::from_fn(|a| w[a] + 2 * ((x >> a) & 1) - 1);
                *b[0].entry(k).or_default() += n;
            }
        }
    }
    let rho = [9, 7, 5, 3, 1];
    for (t, c) in [
        (5, [3; 5]),
        (4, [2; 5]),
        (3, [1; 5]),
        (2, [0; 5]),
        (3, [3; 5]),
        (2, [2; 5]),
        (1, [1; 5]),
        (0, [0; 5]),
        (6, [4; 5]),
        (4, [4; 5]),
        (7, [5, 5, 5, 5, 3]),
        (5, [5, 5, 5, 5, 3]),
        (7, [5, 5, 3, 3, 3]),
        (5, [5, 5, 3, 3, 3]),
        (7, [3; 5]),
        (5, [3; 5]),
    ] {
        let mut z = M::new();
        for (w, n) in &tab[t] {
            let (y, s) = norm(std::array::from_fn(|i| w[i] + rho[i] + c[i]));
            if s != 0 {
                let x: W = std::array::from_fn(|i| y[i] - rho[i]);
                *z.entry(x).or_insert(0i64) += s * n;
            }
        }
        for i in 0..=5 {
            for j in 0..=i.min(2) {
                if let Some(&n) = z.get(&[2 * i, 2 * j, 0, 0, 0]) {
                    if (i, j) == (2, 1) || (i, j) == (2, 2) {
                        println!("{} {c:?} ({i},{j}) {n}", 32 - t)
                    }
                }
            }
        }
    }
}
