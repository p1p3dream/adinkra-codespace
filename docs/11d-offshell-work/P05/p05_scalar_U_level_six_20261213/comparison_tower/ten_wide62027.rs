// Doubled Spin(9) coordinates. Weyl numerator extraction.
use std::collections::BTreeMap as Map;
type W = [i32; 4];
type T = Map<W, i64>;
fn alt(degree: u32) -> T {
    let mut a = Map::<W, i64>::new();
    for m in 0u32..65536 {
        if m.count_ones() != degree {
            continue;
        }
        let w = std::array::from_fn(|i| {
            (0..16)
                .filter(|j| m >> j & 1 == 1)
                .map(|j| 1 - 2 * (j >> i & 1))
                .sum()
        });
        *a.entry(w).or_default() += 1;
    }
    a
}
fn add(m: &mut T, b: &T, k: i64) {
    for (&w, &n) in b {
        *m.entry(w).or_default() += k * n;
    }
}
fn mul(a: &T, b: &T) -> T {
    let mut c = T::new();
    for (&x, &n) in a {
        for (&y, &m) in b {
            *c.entry(std::array::from_fn(|i| x[i] + y[i])).or_default() += n * m;
        }
    }
    c
}
fn fold(mut a: T) -> T {
    let total = a.values().sum::<i64>();
    let mut roots = vec![];
    for i in 0..4 {
        let mut r = [0; 4];
        r[i] = 2;
        roots.push(r);
        for j in i + 1..4 {
            for b in [-2, 2] {
                r[j] = b;
                roots.push(r)
            }
            r[j] = 0
        }
    }
    assert_eq!(roots.len(), 16);
    for r in roots {
        for (w, n) in a.clone() {
            if n != 0 {
                *a.entry(std::array::from_fn(|i| w[i] - r[i])).or_default() -= n;
            }
        }
    }
    a.retain(|w, n| *n != 0 && w[3] >= 0 && w.windows(2).all(|p| p[0] >= p[1]));
    let mut dim = 0;
    for (w, m) in &a {
        let mut n = 1i128;
        let mut d = 1i128;
        let r = [7, 5, 3, 1];
        for i in 0..4 {
            let x = w[i] + r[i];
            n *= x as i128;
            d *= r[i] as i128;
            for j in 0..i {
                n *= ((w[j] + r[j]).pow(2) - x * x) as i128;
                d *= (r[j] * r[j] - r[i] * r[i]) as i128
            }
        }
        assert_eq!(n % d, 0);
        dim += *m * (n / d) as i64;
    }
    assert_eq!(dim, total);
    a
}

mod ledger {
    include!("ten_sparse.rs");
    pub fn raw() -> Vec<([i64; 5], i64)> {
        let ids = [
            0, 0, 0, 0, 2, 2, 6, 12, 12, 14, 17, 17, 20, 21, 28, 29, 44, 44, 45, 77, 104,
        ];
        data()
            .rows
            .into_iter()
            .filter(|(w, _)| w[0] >= 8)
            .filter_map(|(w, r)| {
                let n = ids.iter().map(|&i| r[i]).sum::<i64>();
                assert!(n >= 0);
                (n > 0).then_some((w, n))
            })
            .collect()
    }
}
fn main() {
    let mut sym = vec![T::new(); 5];
    sym[0].insert([0; 4], 1);
    for j in 0..9 {
        for k in 1..5 {
            for (mut w, c) in sym[k - 1].clone() {
                if j < 8 {
                    w[j / 2] += 2 - 4 * (j % 2) as i32;
                }
                *sym[k].entry(w).or_default() += c;
            }
        }
    }
    let raw = ledger::raw();
    let rho = [7, 5, 3, 1];
    let al: Vec<T> = (0..=8).map(alt).collect();
    for k in 3..=8 {
        let mut actual = T::new();
        for &(w, n) in &raw {
            let d = w[0] + k as i64 - 16;
            if d < 0 || d % 2 != 0 {
                continue;
            }
            for (a, c) in &sym[(d / 2) as usize] {
                let mut x: W = std::array::from_fn(|i| w[i + 1] as i32 + a[i] + rho[i]);
                let mut val = c * n;
                for i in 0..4 {
                    if x[i] < 0 {
                        val *= -1;
                        x[i] *= -1;
                    }
                    for j in (1..=i).rev() {
                        if x[j] > x[j - 1] {
                            x.swap(j, j - 1);
                            val *= -1;
                        }
                    }
                }
                if x[3] == 0 || x.windows(2).any(|v| v[0] == v[1]) {
                    continue;
                }
                *actual
                    .entry(std::array::from_fn(|i| x[i] - rho[i]))
                    .or_default() += val;
            }
        }
        let pieces: Vec<_> = (0..=k).map(|i| fold(mul(&al[i], &al[k - i]))).collect();
        let mut sum = T::new();
        for t in &pieces {
            add(&mut sum, t, 1);
        }
        println!("level {k} Alt {:?}", pieces[0]);
        for (w, c) in sum {
            let a = actual.get(&w).copied().unwrap_or(0);
            if a <= c {
                println!(
                    "{w:?} {a}/{c} diff {} parts {:?}",
                    a - c,
                    pieces
                        .iter()
                        .map(|x| x.get(&w).copied().unwrap_or(0))
                        .collect::<Vec<_>>()
                )
            }
        }
    }
}
