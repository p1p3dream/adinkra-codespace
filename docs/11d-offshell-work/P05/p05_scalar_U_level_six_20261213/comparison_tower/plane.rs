// Checks on the multiplicity-one quartic, the boost bound, and Spin(9)
// spectator. No physical matrices or point tables as input.
use std::collections::BTreeMap;
fn dim(x: [i128; 5]) -> i128 {
    let r = [9, 7, 5, 3, 1];
    let y: [i128; 5] = std::array::from_fn(|i| x[i] + r[i]);
    let (mut a, mut b) = (1, 1);
    for i in 0..5 {
        a *= y[i];
        b *= r[i];
        for j in i + 1..5 {
            a *= y[i] * y[i] - y[j] * y[j];
            b *= r[i] * r[i] - r[j] * r[j]
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
type W = [i32; 4];
type Ch = BTreeMap<W, i32>;
fn add(c: &mut Ch, w: W, a: i32) {
    *c.entry(w).or_default() += a;
}
fn plus(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn spin(m: usize) -> W {
    std::array::from_fn(|j| 1 - 2 * ((m >> j & 1) as i32))
}
fn main() {
    let quartic = [[4, 4, 0, 0, 0], [4, 4, 2, 2, 2], [4, 4, 4, 4, 4]].map(dim);
    assert_eq!(quartic, [1144, 17160, 28314]);
    let full = 35 * 34 * 33 * 32 / 24 - 11 * 33 * 32 / 2 + 66;
    assert_eq!(quartic.iter().sum::<i128>(), full);
    assert!(55 * 56 / 2 < 17160);
    println!("quartic pieces {quartic:?} sum {full}; symmetric square of 55 has dimension 1540");
    // In a 3-space null conic take slash (s,t)(-t,s). Test coefficients
    // of the three generators of the binary quadratic.
    let nul = |s: i32, t: i32| [[-s * t, s * s], [-t * t, s * t]];
    let mut loci = 0;
    for s in -3..=3 {
        for t in -3..=3 {
            if (s, t) == (0, 0) {
                continue;
            }
            let a = nul(s, t);
            assert!(a.iter().flatten().any(|&v| v != 0));
            for row in a {
                assert_eq!(row[0] * s + row[1] * t, 0)
            }
            for j in 0..2 {
                assert_eq!(a[0][j] * t, a[1][j] * s)
            }
            loci += 1;
        }
    }
    let heights: Vec<_> = (0..=16)
        .filter(|&j| 4 - j >= 0)
        .map(|j| 8 - j - 4)
        .collect();
    assert_eq!(heights, [4, 3, 2, 1, 0]);
    assert!((0..=16).any(|j| 6 - j >= 0 && 8 - j - 4 < 0)); // relax conic degree
    println!("{loci} conic controls; permitted doubled input heights {heights:?}; relaxed order admits negative");
    // Scale Spin9 weights by four. Each one of eight opposite pairs
    // of spinor weights contributes a choice of half either weight.
    let mut f = Ch::new();
    for m in 0..256 {
        let mut x = [0; 4];
        for j in 0..8 {
            let a = spin(j);
            let s = if m & (1 << j) == 0 { 1 } else { -1 };
            x = plus(x, a.map(|v| v * s));
        }
        add(&mut f, x, 1);
    }
    let mut v = vec![[0; 4]];
    for i in 0..4 {
        for s in [-4, 4] {
            let mut w = [0; 4];
            w[i] = s;
            v.push(w)
        }
    }
    let mut c = Ch::new();
    for i in 0..9 {
        for j in i..9 {
            add(&mut c, plus(v[i], v[j]), 1);
            if i < j {
                for k in j + 1..9 {
                    add(&mut c, plus(plus(v[i], v[j]), v[k]), 1);
                }
            }
        }
    }
    add(&mut c, [0; 4], -1);
    for n in 0..16 {
        let w = spin(n).map(|x| 2 * x);
        for &a in &v {
            add(&mut c, plus(a, w), 1)
        }
        add(&mut c, w, -1)
    }
    assert_eq!(c, f);
    // Weyl denominator constant term, independent of the claimed decomposition.
    let rho = [14, 10, 6, 2];
    let mut mult = 0;
    for a in 0..4 {
        for b in 0..4 {
            for d in 0..4 {
                for e in 0..4 {
                    let p = [a, b, d, e];
                    if (0..4).any(|i| p[..i].contains(&p[i])) {
                        continue;
                    }
                    let inv: usize = (0..4)
                        .map(|i| p[..i].iter().filter(|&&k| k > p[i]).count())
                        .sum();
                    for m in 0..16usize {
                        let w: W = std::array::from_fn(|j| rho[j] - spin(m)[j] * rho[p[j]]);
                        mult += if (inv + m.count_ones() as usize) % 2 == 0 {
                            1
                        } else {
                            -1
                        } * f.get(&w).copied().unwrap_or(0);
                    }
                }
            }
        }
    }
    assert_eq!(mult, 0);
    println!(
        "Spin9 spectator 44+84+128; zero-weight multiplicity {}, invariant multiplicity {mult}",
        f[&[0; 4]]
    );
}
