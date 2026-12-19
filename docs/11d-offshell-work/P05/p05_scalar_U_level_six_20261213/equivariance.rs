type Mat = [[i32; 32]; 32];
const ZERO: Mat = [[0; 32]; 32];
fn tr(a: &Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| a[j][i]))
}
fn add(a: &Mat, b: &Mat, k: i32) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + k * b[i][j]))
}
fn mul(a: &Mat, b: &Mat) -> Mat {
    let mut z = ZERO;
    for i in 0..32 {
        for k in 0..32 {
            if a[i][k] != 0 {
                for j in 0..32 {
                    z[i][j] += a[i][k] * b[k][j]
                }
            }
        }
    }
    z
}
fn comm(a: &Mat, b: &Mat) -> Mat {
    add(&mul(a, b), &mul(b, a), -1)
}
fn s(i: usize) -> i32 {
    1 - 2 * (i.count_ones() % 2) as i32
}
fn main() {
    let mut g = [ZERO; 11];
    let mut j = ZERO;
    let mut id = ZERO;
    for x in 0..32 {
        id[x][x] = 1;
        j[31 - x][x] = s(x & 21);
        g[10][x][x] = s(x);
        for i in 0..5 {
            let b = 1 << i;
            g[2 * i + ((x >> i) & 1)][x ^ b][x] = s(x & (b - 1))
        }
    }
    assert!(tr(&j) == add(&ZERO, &j, -1));
    let mut q = [[0; 11]; 11];
    for u in 0..11 {
        let b = mul(&j, &g[u]);
        assert!(b == tr(&b));
        if u == 10 {
            for i in 0..32 {
                assert_eq!(b[31 - i][i], s(i & 10))
            }
        }
        for v in 0..11 {
            q[u][v] = if u == 10 && v == 10 {
                2
            } else if u < 10 && v == (u ^ 1) {
                1
            } else {
                0
            };
            assert!(add(&mul(&g[u], &g[v]), &mul(&g[v], &g[u]), 1) == add(&ZERO, &id, q[u][v]));
        }
    }
    let mut neg = false;
    let mut n = 0;
    for u in 0..11 {
        for v in 0..u {
            let x = comm(&g[u], &g[v]);
            assert!(add(&mul(&tr(&x), &j), &mul(&j, &x), 1) == ZERO);
            // [ [gamma_u,gamma_v], gamma_w ] = 2 (q_vw gamma_u - q_uw gamma_v)
            for w in 0..11 {
                let y = add(&add(&ZERO, &g[u], 2 * q[v][w]), &g[v], -2 * q[u][w]);
                assert!(comm(&x, &g[w]) == y);
                if y != ZERO {
                    neg |= comm(&x, &g[w]) != add(&ZERO, &y, -1)
                }
                for l in 0..11 {
                    assert_eq!(
                        q[v][w] * q[u][l] - q[u][w] * q[v][l] + q[v][l] * q[u][w]
                            - q[u][l] * q[v][w],
                        0
                    )
                }
                n += 1;
            }
        }
    }
    assert!(neg);
    println!("Spin(11): {n} vector commutators, invariant p^2, 11 symmetric symbols, rest Gram and reversed-sign control pass");
    // Split active and radial copies. Test h and h^2 by the Leibniz rule on every orthogonal plane.
    // Scalar term of h^2 uses 16 delta; cross terms use +2 a_i a_j r_i r_j.
    use std::collections::BTreeMap;
    fn transform(u: usize, v: usize, deg: usize, flip: bool) -> bool {
        let mut z = BTreeMap::<Vec<usize>, i32>::new();
        for i in 0..16 {
            for j in i + 1..=16 {
                if (j == 16) != (deg == 1) {
                    continue;
                }
                let m = if deg == 1 {
                    vec![i, i + 16]
                } else {
                    vec![i, j, i + 16, j + 16]
                };
                let f = if flip && i == 0 { -1 } else { 1 };
                for p in 0..m.len() {
                    let mut t = m.clone();
                    let k = t[p] % 16;
                    let r = if k == u {
                        t[p] += v - u;
                        1
                    } else if k == v {
                        t[p] -= v - u;
                        -1
                    } else {
                        continue;
                    };
                    let mut c = r * f;
                    for a in 0..t.len() {
                        for b in 0..a {
                            if t[a] < t[b] {
                                c = -c
                            }
                        }
                    }
                    t.sort();
                    if t.windows(2).any(|x| x[0] == x[1]) {
                        continue;
                    }
                    *z.entry(t).or_default() += c;
                }
            }
        }
        z.values().all(|n| *n == 0)
    }
    for d in 1..=2 {
        for v in 0..16 {
            for u in 0..v {
                assert!(transform(u, v, d, false))
            }
        }
        assert!(!transform(0, 1, d, true));
    }
    println!("Diagonal so(16), hence Spin(9): h and h^2 invariant on 120 planes; both sign mutations rejected");
}
