// Independent five-bit model: C0..4, A0..4, P; words applied from right to left.
type S = [i64; 32];
fn unit(i: usize) -> S {
    let mut e = [0; 32];
    e[i] = 1;
    e
}
fn sum(a: S, b: S, s: i64) -> S {
    std::array::from_fn(|i| a[i] + s * b[i])
}
fn gamma(j: usize, v: S) -> S {
    let mut r = [0; 32];
    for i in 0..32usize {
        if j == 10 {
            r[i] = if i.count_ones() % 2 == 0 { v[i] } else { -v[i] };
            continue;
        }
        let mask = 1 << (j % 5);
        if (i & mask == 0) == (j < 5) {
            r[i ^ mask] = if (i & (mask - 1)).count_ones() % 2 == 0 {
                v[i]
            } else {
                -v[i]
            };
        }
    }
    r
}
fn pair(a: S, b: S) -> i64 {
    // Invariant spin pairing: append increasing creation operators to vacuum,
    // then transpose each through the form using gamma skewness.
    let mut r = 0;
    for (m, n) in a.into_iter().enumerate() {
        if n == 0 {
            continue;
        }
        let mut v = b;
        let mut sign = 1;
        for j in 0..5 {
            if m >> j & 1 == 1 {
                v = gamma(j, v);
                sign *= -1;
            }
        }
        r += n * v[31] * sign;
    }
    r
}
use std::collections::BTreeMap as Map;
type Z = Map<[usize; 4], i128>;
fn g(i: usize, v: S) -> S {
    if i == 10 {
        gamma(10, v)
    } else {
        sum(
            gamma(i % 5, v),
            gamma(i % 5 + 5, v),
            if i < 5 { 1 } else { -1 },
        )
    }
}
fn shifts() -> Vec<(i128, [(usize, i128); 32])> {
    let mut a = vec![];
    for i in 0..11 {
        for j in 0..i {
            let sign = |k: usize| if (5..10).contains(&k) { -1 } else { 1 };
            a.push((
                -2 * sign(i) * sign(j),
                std::array::from_fn(|m| {
                    let w = g(i, g(j, unit(m)));
                    let k = w.iter().position(|x| *x != 0).unwrap();
                    (k, w[k] as i128)
                }),
            ));
        }
    }
    a
}
fn op(z: &Z, a: &[(i128, [(usize, i128); 32])]) -> Z {
    let mut b = Z::new();
    for (&m, c) in z {
        for (s, p) in a {
            let (i, x) = p[m[0]];
            for j in 1..=3 {
                let (k, y) = p[m[j]];
                let mut w = m;
                w[0] = i;
                w[j] = k;
                w[1..].sort();
                *b.entry(w).or_default() += s * x * y * c;
            }
        }
    }
    b.retain(|_, c| *c != 0);
    b
}
fn main() {
    let a = shifts();
    let roots: [i128; 6] = std::array::from_fn(|j| {
        (0..5)
            .map(|i| {
                let w = if i < j { 4 } else { 2 };
                w * (w + 18 - 4 * i as i128)
            })
            .sum::<i128>()
            - 250
    });
    println!("roots {roots:?}");
    let mut rows = Map::<[usize; 5], [i128; 6]>::new();
    for x in 0..32 {
        let mut powers = vec![Z::from([([x, 31, 31, 31], 1)])];
        for j in 0..6 {
            powers.push(op(&powers[j], &a));
        }
        for k in 0..=6 {
            let mut poly = vec![1];
            for j in 0..6 {
                if j != k {
                    poly.push(0);
                    for i in (1..poly.len()).rev() {
                        poly[i] = poly[i - 1] - poly[i] * roots[j];
                    }
                    poly[0] *= -roots[j];
                }
            }
            let mut out = Z::new();
            for (i, n) in poly.iter().enumerate() {
                for (&w, m) in &powers[i] {
                    *out.entry(w).or_default() += n * m;
                }
            }
            out.retain(|_, c| *c != 0);
            if k == 6 {
                assert!(out.is_empty());
                continue;
            }
            for ([b, i, j, l], c) in out {
                let y = 31 - b;
                let w = [x.min(y), x.max(y), i, j, l];
                rows.entry(w).or_default()[k] += c * pair(unit(y), unit(b)) as i128;
            }
        }
    }
    let denom: [i128; 6] = std::array::from_fn(|i| {
        (0..6)
            .filter(|j| *j != i)
            .map(|j| roots[i] - roots[j])
            .product()
    });
    println!("denoms {denom:?}");
    // Clearing all denominators by a single common multiple.
    let gcd = |mut a: i128, mut b: i128| {
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a.abs()
    };
    let l = denom.iter().fold(1i128, |a, &b| a / gcd(a, b) * b.abs());
    for r in rows.values() {
        assert_eq!((0..6).map(|i| r[i] * (l / denom[i])).sum::<i128>(), 0);
    }
    let mut mat = [[0; 3]; 3];
    for (i, b) in [0, 7, 15].into_iter().enumerate() {
        let r = rows[&[0, b, b, 31, 31]];
        let mut v: [i128; 3] = std::array::from_fn(|j| r[j + 1]);
        let d = v.iter().copied().fold(0, gcd);
        for n in &mut v {
            *n /= d;
        }
        mat[i] = v;
        println!("b {b}: {r:?} => {v:?} scale {d}");
    }
    let det = (0..3)
        .map(|j| {
            mat[0][j]
                * (mat[1][(j + 1) % 3] * mat[2][(j + 2) % 3]
                    - mat[2][(j + 1) % 3] * mat[1][(j + 2) % 3])
        })
        .sum::<i128>();
    assert_ne!(det, 0);
    println!(
        "det {det}, symmetric identity control over {} rows",
        rows.len()
    );
}
