// Column realization, alternate polarization and Pauli strings.
// Compute a Gram determinant from the output keys.
use std::collections::BTreeMap;
const P: i64 = 65537;
fn parity(x: u32) -> i64 {
    if x.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn spin(a: u32, i: u32) -> (u32, i64) {
    if a == 0 {
        return (i, parity(i));
    }
    let b = (a - 1) % 4;
    (
        i ^ (1 << b),
        parity(i >> (b + 1))
            * if a <= 4 {
                1
            } else {
                256 * parity((i >> b) & 1)
            },
    )
}
fn metric(i: u32) -> i64 {
    parity(i & 5)
}
fn apply(j: u32, x: u32) -> Option<(u32, i64)> {
    let b = if j % 2 == 0 { j >> 1 } else { (15 - j) >> 1 };
    if x >> b & 1 != j % 2 {
        return None;
    }
    Some((
        x ^ (1 << b),
        parity(x >> (b + 1)) * if j % 2 == 0 { 2 * metric(j) } else { 1 },
    ))
}
fn wt(j: u32, a: u32) -> i32 {
    if j >> a & 1 == 1 {
        -1
    } else {
        1
    }
}
fn modinv(x: i64) -> i64 {
    let mut r = 1;
    for _ in 0..16 {
        r = r * r % P * x % P
    }
    assert_eq!((r * x).rem_euclid(P), 1);
    r
}
fn main() {
    for j in 0..16 {
        for a in 0..=8 {
            let (i, u) = spin(a, j);
            let (q, v) = spin(a, 15 - i);
            assert_eq!(q, 15 - j);
            assert_eq!(u * metric(i), v * metric(j));
            for b in 0..=8 {
                let (l, s) = spin(b, i);
                let (m, t) = spin(b, j);
                let (n, f) = spin(a, m);
                assert_eq!(n, l);
                assert_eq!((s * u + t * f).rem_euclid(P), if a == b { 2 } else { 0 });
            }
        }
        for x in 0..256 {
            let val = |j| {
                apply(j, x)
                    .map(|(y, u)| {
                        let (z, v) = apply(15 - j, y).unwrap();
                        assert_eq!(z, x);
                        v * u
                    })
                    .unwrap_or(0)
            };
            assert_eq!(val(j) + val(15 - j), 2 * metric(j));
        }
    }
    for target in [0, 1] {
        let mut cols = vec![];
        for i in 0..16 {
            for j in 0..i {
                for k in 0..j {
                    for x in 0..256u32 {
                        let ok = (0..4).all(|a| {
                            let mut s = wt(i, a) + wt(j, a) + wt(k, a);
                            for b in 0..8 {
                                if (x >> b) & 1 == 1 {
                                    s += wt(2 * b, a)
                                }
                            }
                            s == target + if a == 0 { 4 } else { 0 }
                        });
                        if ok {
                            cols.push(([i, j, k], x));
                        }
                    }
                }
            }
        }
        let mut map = BTreeMap::new();
        for (d, &(l, x)) in cols.iter().enumerate() {
            for r in 0..3 {
                for a in 0..9 {
                    let (h, c) = spin(a, l[r]);
                    if let Some((y, s)) = apply(h, x) {
                        let key = (a, y, (1 << l[(r + 1) % 3]) | (1u32 << l[(r + 2) % 3]));
                        map.entry(key)
                            .or_insert_with(Vec::new)
                            .push((d, c * s * if r == 1 { -1 } else { 1 }));
                    }
                }
            }
        }
        let n = cols.len();
        let mut gram = vec![vec![0i64; n]; n];
        for (&(axis, _, _), row) in &map {
            for &(i, x) in row {
                for &(j, y) in row {
                    gram[i][j] = (gram[i][j] + x * y * if axis > 4 { -1 } else { 1 }) % P;
                }
            }
        }
        let mut det = 1;
        for i in 0..n {
            let p = (i..n).find(|&j| gram[j][i] != 0).expect("singular gram");
            if i != p {
                gram.swap(i, p);
                det = -det
            }
            let u = gram[i][i];
            det = det * u % P;
            let v = modinv(u);
            for j in i + 1..n {
                let k = gram[j][i] * v % P;
                if k != 0 {
                    for b in i..n {
                        gram[j][b] = (gram[j][b] - k * gram[i][b]) % P;
                    }
                }
            }
        }
        println!(
            "target {target}, {} rows, {n} columns, Gram determinant {} mod {P}",
            map.len(),
            det.rem_euclid(P)
        );
        assert_eq!(n, if target == 0 { 1088 } else { 768 });
    }
}
