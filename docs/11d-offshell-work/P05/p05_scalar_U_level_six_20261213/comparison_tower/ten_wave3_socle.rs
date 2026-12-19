// Independent character count for the Y socle after incoming gauge.
use std::collections::BTreeMap as Map;
type W = [i32; 4];
type C = Map<W, i64>;
fn mul(a: &C, b: &C) -> C {
    let mut c = C::new();
    for (x, u) in a {
        for (y, v) in b {
            *c.entry(std::array::from_fn(|i| x[i] + y[i])).or_default() += u * v;
        }
    }
    c
}
fn sub(mut a: C, b: &C) -> C {
    for (&w, n) in b {
        *a.entry(w).or_default() -= n;
    }
    assert!(a.values().all(|&v| v >= 0));
    a
}
fn sym(x: &[W], d: usize) -> C {
    if d == 0 {
        return C::from([([0; 4], 1)]);
    }
    let mut a = C::new();
    for (i, w) in x.iter().enumerate() {
        for (y, n) in sym(&x[i..], d - 1) {
            *a.entry(std::array::from_fn(|k| w[k] + y[k])).or_default() += n;
        }
    }
    a
}
fn highest(mut a: C) -> C {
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

    assert!(a.values().all(|&v| v > 0));
    a
}
fn main() {
    let x: Vec<W> = (0..16)
        .map(|m| std::array::from_fn(|i| if m >> i & 1 == 0 { -1 } else { 1 }))
        .collect();
    let v: C = (-4i32..5)
        .map(|m| {
            (
                std::array::from_fn(|i| {
                    if m.abs() == 1 + i as i32 {
                        2 * m.signum()
                    } else {
                        0
                    }
                }),
                1,
            )
        })
        .collect();
    let keys = [[4, 0, 0, 0], [2, 2, 2, 0], [3, 1, 1, 1]];
    let mut a = [[0i64; 4]; 4];
    let mut sum = 0;
    for d in 0..=3 {
        let mut size = 0;
        for j in 0..=d {
            let mut g = mul(&sym(&x, d - j), &sym(&x, j));
            if d >= 2 {
                for r in 0..=2 {
                    if j >= r && d - j >= 2 - r {
                        let b = mul(&sym(&x, d - j - (2 - r)), &sym(&x, j - r));
                        g = if r == 1 {
                            sub(g, &mul(&v, &b))
                        } else {
                            sub(g, &b)
                        };
                    }
                }
            }
            size += g.values().sum::<i64>();
            let w = highest(g);
            let hit = keys.map(|k| w.get(&k).copied().unwrap_or(0));
            println!("Gamma {d} count {j} F-overlap {hit:?}");
            a[d][j] = hit.iter().sum();
        }
        assert_eq!(size, [1, 32, 517, 5632][d]);
        sum += if d % 2 == 1 { size } else { -size };
    }
    assert_eq!(sum, 5146);
    let n: [i64; 4] = std::array::from_fn(|j| a[3][j] - a[2][j] + a[1][j] - a[0][j]);
    assert_eq!(n, [1, 0, 1, 1]);
    let r = sub(sym(&x, 3), &sym(&x, 1));
    let s = highest(mul(&sym(&x, 1), &r));
    let q = sub(sym(&x, 2), &sym(&x, 0));
    let t = highest(mul(&v, &q));
    for k in keys {
        assert_eq!(s.get(&k), t.get(&k));
    }
    let hits = keys.map(|k| s.get(&k).copied().unwrap_or(0));
    assert_eq!(hits, [1, 1, 0]);
    println!("quartic and relation source before mixed multiplication {hits:?}");
    println!("socle compact invariants {n:?}");
}
