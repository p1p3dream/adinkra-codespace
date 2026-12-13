use std::{env, fs};
const N: usize = 256;
const S: i64 = 448;
fn s(n: u32) -> i64 {
    if n & 1 == 0 {
        1
    } else {
        -1
    }
}
fn q(j: usize, x: usize) -> (usize, i64) {
    let b = 1 << j.min(15 - j);
    (
        x ^ b,
        if (x & b != 0) == (j < 8) {
            0
        } else {
            s((x & (b - 1)).count_ones())
                * if j < 8 {
                    1
                } else {
                    2 * s((j & 5).count_ones())
                }
        },
    )
}
fn ph(v: i64, n: i32) -> (i64, i64) {
    match n.rem_euclid(4) {
        0 => (v, 0),
        1 => (0, v),
        2 => (-v, 0),
        _ => (0, -v),
    }
}
fn bp(x: usize, sh: i32) -> i32 {
    let y = 255 ^ x;
    let inv: u32 = (0..8)
        .filter(|i| x >> i & 1 != 0)
        .map(|i| (y & ((1 << i) - 1)).count_ones())
        .sum();
    2 * sh + (1 + 2 * sh) * x.count_ones() as i32 + 2 * inv as i32
}
fn main() {
    let ar: Vec<_> = env::args().collect();
    let b = fs::read(&ar[1]).unwrap();
    assert_eq!(&b[..8], b"SQPGATE1");
    let ga = |k: usize, i: usize, j: usize| {
        let p: usize = 72 + 2 * (k * 1024 + i * 32 + j);
        i16::from_le_bytes([b[p], b[p + 1]]) as i64
    };
    let mut k = vec![0i64; N * N];
    for l in fs::read_to_string(&ar[2]).unwrap().lines() {
        let a: Vec<i64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        k[a[0] as usize * N + a[1] as usize] = a[2];
    }
    let mut pre = vec![0i64; 16 * N * N];
    for l in fs::read_to_string(&ar[3]).unwrap().lines().skip(1) {
        let a: Vec<i64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        pre[(a[0] as usize - 16) * N * N + a[1] as usize * N + a[2] as usize] = a[3];
    }
    let mut deckbad = 0;
    let mut omitbad = 0;
    let mut signbad = 0;
    let mut lost = 0;
    let mut adj = 0;
    let mut wt = 0;
    let mut ht = 0;
    // m3=a I+K/7, V3=a I-K/7 for scalar endpoint with matched symbolic cubic part.
    // Products below contain a with degree at most one; two evaluations identify the polynomial.
    // Cross pairing for archived E(M)^sharp=E(M^dagger), not an unshifted even adjoint.
    // Bottom argument u has physical parity p and total parity p+1, so Bhat(u_E,v_F)=(-1)^p B(u,v).
    let mut nh = 0;
    for sh in [0, 1] {
        for x in 0usize..N {
            for y in 0usize..N {
                let p = (x.count_ones() as i32 + sh) & 1;
                let l = ph(k[(255 ^ y) * N + x], bp(255 ^ y, sh));
                // Total odd backward block H(2K/7) has reverse block H(-2K^dagger/7).
                let r = ph(-k[(255 ^ x) * N + y], bp(x, sh) + 2 * p + 2 * (p + 1));
                assert_eq!(l, r);
                nh += 1;
            }
        }
    }
    println!("Odd suspended homotopy sharp: {nh} signed cells, reverse block -Z^dagger.");
    for a in [0, 1] {
        for label in 0..32 {
            let (j, p, n) = if label >= 16 {
                (label - 16, 1, 0)
            } else {
                let entries: Vec<_> = (0..16)
                    .map(|i| (i, ga(2, i, label) - 2 * ga(7, i, label)))
                    .filter(|x| x.1 != 0)
                    .collect();
                assert_eq!(entries.len(), 1);
                (entries[0].0, 0, entries[0].1)
            };
            // Twice the Taylor coefficients of (p+δ n)/s up to degree three, s²=1−2δ.
            let qt = [2 * p, 2 * (p + n), 3 * p + 2 * n, 5 * p + 3 * n];
            let qs = 2 * p;
            let bit = 1 << j.min(15 - j);
            let mut lf = vec![[0i64; 3]; N * N];
            let mut lr = lf.clone();
            for y in 0..N {
                for x in 0..N {
                    let cell = y * N + x;
                    let (u, sx) = q(j, x);
                    let v = y ^ bit;
                    let (_, sy) = q(j, v);
                    let fi = |i: usize, y: usize, x: usize, sg: i64| {
                        let id = i64::from(y == x);
                        match i {
                            0 => S * id,
                            1 => 9 * S * id,
                            2 => 93 * S * id / 2,
                            3 => a * S * id + sg * k[y * N + x],
                            _ => unreachable!(),
                        }
                    };
                    let calc = |t: usize, rev: bool, sg: i64| {
                        let n = t + 1;
                        if rev {
                            qs * sy * fi(n, v, x, sg)
                                - (0..=n)
                                    .map(|i| qt[i] * fi(n - i, y, u, sg) * sx)
                                    .sum::<i64>()
                        } else {
                            (0..=n)
                                .map(|i| qt[i] * sy * fi(n - i, v, x, sg))
                                .sum::<i64>()
                                - qs * fi(n, y, u, sg) * sx
                        }
                    };
                    let (mut f, mut r, mut h) = ([0; 3], [0; 3], [0; 3]);
                    for t in 0..3 {
                        f[t] = calc(t, false, 1);
                        r[t] = calc(t, true, 1);
                        h[t] = calc(t, false, -1);
                    }
                    lf[cell] = f;
                    lr[cell] = r;
                    for t in 0..3 {
                        // Reciprocal V versus actual M. q_t0=q_s0; products scaled by 2*S.
                        let w = if t == 2 {
                            2 * qs * (sy * k[v * N + x] - k[y * N + u] * sx)
                        } else {
                            0
                        };
                        assert_eq!(f[t] - h[t], w);
                        ht += 1;
                        if w != 0 {
                            omitbad += 1;
                            assert_eq!(w, -2 * qs * pre[j * N * N + cell]);
                        }
                        // Same-direction reciprocal satisfies reverse-adjoint times V = scalar Gram. Accumulate at scale 2 more.
                        let twice_m = [2, 18, 93];
                        let prod = |l: [i64; 3]| {
                            (0..=t)
                                .map(|i| twice_m[i] * (l[t - i] + r[t - i]))
                                .sum::<i64>()
                        };
                        assert_eq!(prod(h), 0);
                        assert_eq!(prod(f), 2 * w);
                        wt += 1;
                        let wrong = (0..=t)
                            .map(|i| twice_m[i] * (h[t - i] - r[t - i]))
                            .sum::<i64>();
                        signbad += usize::from(wrong != 0);
                    }
                    // Cubic diagonal products: M^sharp M and M^sharp V.
                    let id = i64::from(y == x);
                    let g = (2 * a + 837) * S * id;
                    assert_eq!(
                        fi(3, y, x, 1) + fi(3, y, x, 1) + 837 * S * id,
                        g + 2 * k[cell]
                    );
                    assert_eq!(fi(3, y, x, 1) + fi(3, y, x, -1) + 837 * S * id, g);
                    // An allowed formal quartic jet variation K/7 on one even map changes the cubic upper block, not the lower jets.
                    if a == 0 && qs * (sy * k[v * N + x] - k[y * N + u] * sx) != 0 {
                        lost += 1;
                    }
                }
            }
            // L_+^dagger is the *reverse* minus arrow, not the forward reciprocal. The latter includes a separate inverse minus.
            for sh in [0, 1] {
                for x in 0usize..N {
                    for y in 0usize..N {
                        for t in 0..3 {
                            let l = ph(lf[(255 ^ y) * N + x][t], bp(255 ^ y, sh));
                            let r = ph(
                                lr[(255 ^ x) * N + y][t] * s(x.count_ones() + sh as u32),
                                bp(x, sh) - 1,
                            );
                            assert_eq!(l, r);
                            if l != (0, 0) {
                                deckbad += 1;
                            }
                            adj += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(deckbad > 0 && omitbad > 0 && signbad > 0 && lost > 0);
    println!("Passed signed reconstructed-edge model: 32 transported labels; cubic jets affine in a3 (two independent scalar evaluations).");
    println!("Entry-coefficient checks: reverse adjoint {adj}; forward versus reciprocal divided defect {ht}; roundtrip and reciprocal upper products {wt} each.");
    println!("Omit homotopy difference detected {omitbad}; wrong inverse-upper sign {signbad}; unpaired deck reversal {deckbad}; invisible quartic variation changed {lost} cubic-upper cells.");
    println!("Precision: diagonal through δ^3, divided upper through δ^2. Missing literal cubic upper sensitivity to order-four commutator is nonzero.");
}
