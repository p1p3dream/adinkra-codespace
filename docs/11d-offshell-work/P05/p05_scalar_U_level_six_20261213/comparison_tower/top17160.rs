// Integral CAR checks in the 12-mode weight-zero sector.
use std::collections::BTreeMap as M;
type Vec12 = M<u16, i64>;
type P = [[i64; 2]; 2];
fn inc(x: &mut Vec12, m: u16, a: i64) {
    if a == 0 {
        return;
    }
    let b = x.get(&m).copied().unwrap_or(0) + a;
    if b == 0 {
        x.remove(&m);
    } else {
        x.insert(m, b);
    }
}
fn c(x: &Vec12, i: usize, w: [i64; 2], p: P, t: i64) -> Vec12 {
    let mut out = M::new();
    for (&m, &k) in x {
        for j in 0..2 {
            let bit = 1u16 << (2 * i + j);
            let s = if (m & (bit - 1)).count_ones() % 2 == 0 {
                k
            } else {
                -k
            };
            let a = if m & bit != 0 {
                w[j]
            } else {
                -t * (p[j][0] * w[0] + p[j][1] * w[1])
            };
            inc(&mut out, m ^ bit, s * a);
        }
    }
    out
}
fn check(p: P, t: i64, w: [i64; 2], z: [i64; 2]) {
    let mut pair = 0;
    for j in 0..2 {
        for a in 0..2 {
            pair += w[j] * p[j][a] * z[a]
        }
    }
    assert_ne!(pair, 0);
    let mut count = 0;
    for m in 0..4096u16 {
        let x = M::from([(m, 1)]);
        for i in 0..6 {
            let a = c(&x, i, w, p, t);
            let b = c(&x, i, z, p, t);
            assert_eq!(c(&a, i, w, p, t).len(), 0);
            assert_eq!(c(&b, i, z, p, t).len(), 0);
            let mut v = c(&b, i, w, p, t);
            for (m, k) in c(&a, i, z, p, t) {
                inc(&mut v, m, k)
            }
            assert_eq!(v, M::from([(m, -2 * t * pair)]));
            count += 1;
        }
    }
    println!(
        "t={t}, mixed square {}, {count} mask-axis controls",
        -2 * t * pair
    );
}
fn main() {
    let p = [[0, 1], [1, 0]];
    let q = [[1, 0], [0, -1]];
    for t in [1, -2] {
        check(p, t, [1, 0], [0, 1]);
        check(q, t, [1, 1], [1, -1]);
    }
    // Independent witness over the first line: product (1+t a_i b_i)
    // of disjoint adjacent pairs. Verify each coefficient as a polynomial.
    let mut v: Vec<Vec12> = vec![M::new(); 8];
    for block in 0u16..64 {
        let m = (0..6)
            .filter(|j| block >> j & 1 == 1)
            .map(|j| 3 << (2 * j))
            .sum();
        v[block.count_ones() as usize].insert(m, 1);
    }
    let z = [[0; 2]; 2];
    let mut sign_bad = 0;
    for i in 0..6 {
        for k in 0..8 {
            let mut y = c(&v[k], i, [1, 0], z, 0);
            if k > 0 {
                let a = c(&v[k - 1], i, [1, 0], p, 1);
                let b = c(&v[k - 1], i, [1, 0], z, 0);
                for (m, n) in a {
                    inc(&mut y, m, n)
                }
                for (m, n) in b {
                    inc(&mut y, m, -n)
                }
            }
            assert!(y.is_empty());
        }
        if !c(&v[0], i, [1, 0], p, -2).is_empty() {
            sign_bad += 1
        }
    }
    assert_eq!(v[0], M::from([(0, 1)]));
    assert_eq!(sign_bad, 6);
    // The second ray's span consists of f0=f2 and f1=f3
    // in undivided symmetric tensor entries.
    let cube = |a: i64, b: i64| [a * a * a, a * a * b, a * b * b, b * b * b];
    let row = |x: [i64; 4]| x[0] - x[2];
    assert_eq!(
        [row(cube(1, 1)), row(cube(1, -1)), row(cube(1, 0))],
        [0, 0, 1]
    );
    println!("first ray: 48 polynomial vacuum checks, wrong sign detected on {sign_bad} axes; second ray separator f0-f2=1 on first vacuum");
}
