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
    let mut tab = vec![M::new(); 10];
    tab[0].insert([0; 5], 1i64);
    for x in (0..32).rev() {
        for i in (1..=9).rev() {
            let (u, b) = tab.split_at_mut(i);
            for (w, &n) in &u[i - 1] {
                let k: W = std::array::from_fn(|a| w[a] + 1 - 2 * ((x >> a) & 1));
                *b[0].entry(k).or_default() += n;
            }
        }
    }
    let rho = [9, 7, 5, 3, 1];
    let weights: Vec<W> = (-5i32..=5)
        .map(|i| {
            std::array::from_fn(|j| {
                if i.abs() as usize == j + 1 {
                    2 * i.signum()
                } else {
                    0
                }
            })
        })
        .collect();
    for (w, k, expect) in [
        ([3; 5], 9, 6),
        ([3, 3, 1, 1, 1], 9, 9),
        ([4; 5], 8, 4),
        ([3; 5], 7, 4),
    ] {
        let base: W = std::array::from_fn(|j| w[j] + rho[j]);
        let mut sym = M::new();
        for (i, a) in weights.iter().enumerate() {
            for b in &weights[i..] {
                let (y, s) = norm(std::array::from_fn(|j| base[j] + a[j] + b[j]));
                if s != 0 {
                    *sym.entry(y).or_insert(0) += s
                }
            }
        }
        let multiplicity = |b: W| -> i64 {
            tab[k]
                .iter()
                .map(|(t, n)| {
                    let (y, s) = norm(std::array::from_fn(|j| b[j] + t[j]));
                    if y == rho {
                        s * n
                    } else {
                        0
                    }
                })
                .sum()
        };
        let n: i64 = sym.iter().map(|(&b, &r)| multiplicity(b) * r).sum();
        assert_eq!(n, expect);
        assert_eq!(multiplicity(base), 1);
        println!("{w:?} theta{k} symmetric {n} trace 1 harmonic {}", n - 1);
    }
}
