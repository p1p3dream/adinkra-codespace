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

fn main() {
    let v: Vec<W> = (0..9)
        .map(|i| {
            std::array::from_fn(|a| {
                if a == i / 2 {
                    if i % 2 == 0 {
                        2
                    } else {
                        -2
                    }
                } else {
                    0
                }
            })
        })
        .collect();
    let mut b = T::new();
    let mut e = T::new();
    for (i, &x) in v.iter().enumerate() {
        *b.entry(x).or_default() += 1;
        for y in &v[..i] {
            *e.entry(std::array::from_fn(|a| x[a] + y[a])).or_default() += 1;
        }
    }
    let mut z = mul(&alt(1), &b);
    add(&mut z, &alt(1), -1);
    let mut w = alt(3);
    add(&mut w, &z, -1);
    let mut g = alt(2);
    add(&mut g, &e, -1);
    for f in [z, w] {
        for h in [&e, &g] {
            let p = fold(mul(&f, h));
            println!(
                "{} {} Z {} W {}",
                f.values().sum::<i64>(),
                h.values().sum::<i64>(),
                p[&[3, 1, 1, 1]],
                p[&[3, 3, 1, 1]]
            );
        }
    }
}
