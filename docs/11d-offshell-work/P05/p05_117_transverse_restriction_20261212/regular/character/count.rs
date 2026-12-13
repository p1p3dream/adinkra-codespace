// Exact character check. No evaluation rows or modular arithmetic.
use std::collections::BTreeMap;
type W = [i32; 4];
type Sum = BTreeMap<W, i64>;
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] - b[i])
}
fn dom(a: W) -> bool {
    a.windows(2).all(|p| p[0] >= p[1])
}
fn accumulate(x: &mut Sum, y: &Sum, c: i64) {
    for (&w, &n) in y {
        *x.entry(w).or_default() += c * n;
    }
}
fn difference(mut x: Sum, y: &Sum) -> Sum {
    accumulate(&mut x, y, -1);
    assert!(x.values().all(|&n| n >= 0));
    x.retain(|_, n| *n != 0);
    x
}
// GL4 irreducible multiplicities. Remove the SAME determinant twist from
// each spinorial representation. Tensor by a minuscule exterior power.
fn pieri(x: &Sum, k: u32, sgn: i32) -> Sum {
    let mut y = Sum::new();
    for (&w, &n) in x {
        for mask in 0..16i32 {
            if mask.count_ones() != k {
                continue;
            }
            let a = add(w, std::array::from_fn(|i| sgn * ((mask >> i) & 1)));
            if dom(a) {
                *y.entry(a).or_default() += n
            }
        }
    }
    y
}
fn gl_dim(x: &Sum) -> i64 {
    x.iter()
        .map(|(w, n)| {
            let mut p = 1i64;
            for j in 1..4 {
                for i in 0..j {
                    p *= i64::from(w[i] - w[j] + (j - i) as i32);
                }
            }
            assert_eq!(p % 12, 0);
            n * (p / 12)
        })
        .sum()
}
fn hom(x: &Sum, y: &Sum) -> i64 {
    x.iter().map(|(w, n)| n * y.get(w).unwrap_or(&0)).sum()
}
fn gl4() -> (i64, i64) {
    let s: Sum = (0..=4)
        .map(|k| (std::array::from_fn(|i| i32::from(i < k)), 1))
        .collect();
    let mut x = pieri(&s, 1, 1);
    accumulate(&mut x, &pieri(&s, 1, -1), 1);
    // 432=(exterior^2 W + W W* + exterior^2 W* - 1) S
    let mut y = pieri(&s, 2, 1);
    accumulate(&mut y, &pieri(&s, 2, -1), 1);
    accumulate(&mut y, &pieri(&pieri(&s, 1, -1), 1, 1), 1);
    let y = difference(y, &s);
    assert_eq!((gl_dim(&x), gl_dim(&y)), (128, 432));
    println!("GL4 highest weight (common twist suppressed): X Y");
    for w in x.keys() {
        println!("{w:?}: {} {}", x[w], y.get(w).unwrap_or(&0));
    }
    (hom(&x, &x), hom(&x, &y))
}
// Independent weight calculation in doubled coordinates.
fn mul(x: &Sum, y: &Sum) -> Sum {
    let mut z = Sum::new();
    for (&a, &m) in x {
        for (&b, &n) in y {
            *z.entry(add(a, b)).or_default() += m * n;
        }
    }
    z
}
fn highest(mut x: Sum, b4: bool) -> Sum {
    // multiply by the Weyl denominator without the rho shift.
    let e = |i: usize| -> W { std::array::from_fn(|j| if i == j { 2 } else { 0 }) };
    let mut roots = vec![];
    for i in 0..4 {
        if b4 {
            roots.push(e(i));
        }
        for j in i + 1..4 {
            roots.push(sub(e(i), e(j)));
            if b4 {
                roots.push(add(e(i), e(j)));
            }
        }
    }
    for root in roots {
        for (w, n) in x.clone() {
            *x.entry(sub(w, root)).or_default() -= n;
        }
        x.retain(|_, n| *n != 0);
    }
    x.retain(|w, _| dom(*w) && (!b4 || w[3] >= 0));
    assert!(x.values().all(|&n| n > 0));
    x
}
fn spin9dim(w: W) -> i64 {
    let num = |v: W| -> i128 {
        let a = v.map(i128::from);
        let mut n = a.iter().product::<i128>();
        for j in 1..4 {
            for i in 0..j {
                n *= a[i] * a[i] - a[j] * a[j];
            }
        }
        n
    };
    let rho = [7, 5, 3, 1];
    let n = num(add(w, rho));
    assert_eq!(n % num(rho), 0);
    (n / num(rho)) as i64
}
fn verify(z: &Sum, expected: i64) -> Sum {
    let dim = z.values().sum::<i64>();
    let g = highest(z.clone(), false);
    let b = highest(z.clone(), true);
    let ordinary: Sum = g
        .iter()
        .map(|(w, n)| {
            (
                w.map(|v| {
                    assert_eq!(v % 2, 0);
                    v / 2
                }),
                *n,
            )
        })
        .collect();
    assert_eq!(gl_dim(&ordinary), dim);
    assert_eq!(b.iter().map(|(&w, n)| spin9dim(w) * n).sum::<i64>(), dim);
    assert_eq!(g[&[0; 4]], expected);
    let sl4: i64 = g.iter().filter(|(w, _)| w[0] == w[3]).map(|(_, n)| n).sum();
    assert!(sl4 > expected);
    println!(
        "dim {dim}: GL4 {}, SL4 {sl4}, torus {}, Spin9 types {}, copies {}",
        g[&[0; 4]],
        z[&[0; 4]],
        b.len(),
        b.values().sum::<i64>()
    );
    b
}
fn main() {
    let (a, b) = gl4();
    let v: Sum = (std::iter::once([0; 4]).chain((0..8).map(|i| {
        std::array::from_fn(|j| {
            if i / 2 == j {
                if i % 2 == 0 {
                    2
                } else {
                    -2
                }
            } else {
                0
            }
        })
    })))
    .map(|w| (w, 1))
    .collect();
    let s: Sum = (0..16)
        .map(|i| {
            (
                std::array::from_fn(|j| if (i >> j) & 1 == 1 { 1 } else { -1 }),
                1,
            )
        })
        .collect();
    let mut two = Sum::new();
    for &u in v.keys() {
        for &w in v.keys() {
            if u < w {
                *two.entry(add(u, w)).or_default() += 1;
            }
        }
    }
    let x = difference(mul(&v, &s), &s);
    let y = difference(mul(&two, &s), &mul(&v, &s));
    assert_eq!(
        (x.values().sum::<i64>(), y.values().sum::<i64>()),
        (128, 432)
    );
    let xx = mul(&x, &x);
    let xy = mul(&x, &y);
    let mut tot = xx.clone();
    accumulate(&mut tot, &xy, 1);
    let mut pieces = verify(&xx, a);
    accumulate(&mut pieces, &verify(&xy, b), 1);
    assert_eq!(pieces, verify(&tot, a + b));
    assert_eq!((a, b), (22, 28));
    assert_eq!(pieces.values().sum::<i64>(), a + b);
    println!(
        "per odd sector {} + {} = {}; both count parities {}",
        a,
        b,
        a + b,
        2 * (a + b)
    );
}
