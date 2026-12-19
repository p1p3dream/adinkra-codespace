// Different counting route: Newton identities, complementary polarization,
// Racah-Speiser folding against the half-spin exterior character.
use std::collections::BTreeMap;
type W = [i32; 5];
type Ch = BTreeMap<W, i64>;
fn plus(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn add(c: &mut Ch, u: W, n: i64) {
    *c.entry(u).or_default() += n
}
fn size(c: &Ch) -> i64 {
    c.values().sum()
}
fn bump(a: &mut Ch, c: &Ch, k: i64) {
    for (&u, &n) in c {
        add(a, u, n * k)
    }
}
fn main() {
    let r = [8, 6, 4, 2, 0];
    let spin: Vec<W> = (0..32)
        .map(|m| std::array::from_fn(|j| 1 - 2 * ((m >> j) & 1)))
        .collect();
    let mut one = Ch::new();
    let mut double = Ch::new();
    let mut triple = Ch::new();
    for &a in &spin {
        add(&mut one, a, 1);
        add(&mut double, plus(a, a), 1);
        add(&mut triple, a.map(|x| 3 * x), 2);
        for &b in &spin {
            add(&mut double, plus(a, b), 1);
            add(&mut triple, plus(plus(a, a), b), 3);
            for &c in &spin {
                add(&mut triple, plus(a, plus(b, c)), 1);
            }
        }
    }
    for n in double.values_mut() {
        assert_eq!(*n % 2, 0);
        *n /= 2
    }
    for n in triple.values_mut() {
        assert_eq!(*n % 6, 0);
        *n /= 6
    }
    // Gamma3-Gamma2+Gamma1-Gamma0 = Sym3 - Sym2 - V10 L + V10.
    let mut y = triple;
    bump(&mut y, &double, -1);
    for j in 0..5 {
        for s in [-2, 2] {
            let mut a = [0; 5];
            a[j] = s;
            add(&mut y, a, 1);
            for &b in &spin {
                add(&mut y, plus(a, b), -1)
            }
        }
    }
    y.retain(|_, n| *n != 0);
    assert_eq!(size(&y), 5146);
    let minus: Vec<_> = spin
        .iter()
        .filter(|w| w.iter().product::<i32>() < 0)
        .collect();
    let mut f = Ch::new();
    for m in 0..65536 {
        let mut w = [0; 5];
        for j in 0..16 {
            if m >> j & 1 != 0 {
                w = plus(w, *minus[j])
            }
        }
        add(&mut f, w, 1);
    }
    // Extract the half-spin exterior irreps by factors of the Weyl denominator.
    for i in 0..5 {
        for j in i + 1..5 {
            for z in [-2, 2] {
                let mut a = [0; 5];
                a[i] = -2;
                a[j] = z;
                for (u, n) in f.clone() {
                    add(&mut f, plus(u, a), -n)
                }
                f.retain(|_, n| *n != 0);
            }
        }
    }
    f.retain(|w, _| w[0] >= w[1] && w[1] >= w[2] && w[2] >= w[3] && w[3] >= w[4].abs());
    assert!(f.values().all(|&m| m > 0));
    let mut out = Ch::new();
    for (a, m) in f {
        for (&b, &n) in &y {
            let mut x = plus(plus(a, r), b);
            let neg = x.iter().filter(|&&v| v < 0).count() % 2;
            x = x.map(i32::abs);
            let mut parity = 1;
            for i in 0..5 {
                for j in i + 1..5 {
                    if x[i] < x[j] {
                        x.swap(i, j);
                        parity *= -1;
                    }
                }
            }
            if x.windows(2).any(|v| v[0] == v[1]) {
                continue;
            }
            if neg == 1 {
                x[4] = -x[4];
            }
            add(
                &mut out,
                std::array::from_fn(|i| x[i] - r[i]),
                m * n * parity,
            );
        }
    }
    out.retain(|_, n| *n != 0);
    let prod = |w: W| {
        let mut z = 1i128;
        for i in 0..5 {
            for j in i + 1..5 {
                z *= i128::from(w[i] * w[i] - w[j] * w[j]);
            }
        }
        z
    };
    let mut count = 0;
    let mut dim = 0;
    for (&w, &n) in &out {
        assert!(n > 0);
        let d = prod(plus(w, r)) / prod(r);
        dim += d * i128::from(n);
        if (0..5).map(|j| w[j] * (w[j] + 2 * r[j])).sum::<i32>() == 117 {
            println!("117 {w:?} dim {d} copies {n}");
            assert_eq!(d, 560);
            count += n;
        }
    }
    assert_eq!(dim, 5146 * 65536);
    println!(
        "sum {dim}; scalar {}; vector {}; total 117 components {}",
        out[&[0; 5]],
        out[&[2, 0, 0, 0, 0]],
        count * 560 * 65536
    );
}
