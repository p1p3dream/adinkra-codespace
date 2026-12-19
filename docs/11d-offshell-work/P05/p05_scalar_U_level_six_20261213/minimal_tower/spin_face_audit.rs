// Lowest lines in the complement presentation. 9-vector exterior square
// instead of commutator coordinates on the algebra.
use std::collections::BTreeMap;
type W = [i32; 4];
type A = [[i64; 16]; 16];
fn minus(a: A, b: A) -> A {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] - b[i][j]))
}
fn mul(a: A, b: A) -> A {
    let mut z = [[0; 16]; 16];
    for k in 0..16 {
        for j in 0..16 {
            for i in 0..16 {
                z[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    z
}
fn comm(a: A, b: A) -> A {
    minus(mul(a, b), mul(b, a))
}
fn plus(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn w(i: usize) -> W {
    std::array::from_fn(|j| if i & (1 << j) == 0 { -1 } else { 1 })
}
fn v(i: usize) -> W {
    std::array::from_fn(|j| {
        if j == i {
            2
        } else if j + 4 == i {
            -2
        } else {
            0
        }
    })
}
fn sign(mask: usize, i: usize) -> i64 {
    if (mask >> (i + 1)).count_ones() % 2 == 1 {
        -1
    } else {
        1
    }
}
fn c(i: usize) -> i64 {
    if (i & 5).count_ones() % 2 == 1 {
        -1
    } else {
        1
    }
}
const P: i64 = 32003;
type Row = BTreeMap<usize, i64>;
fn update(b: &mut [Option<Vec<(usize, i64)>>], mut row: Row) -> bool {
    while let Some((j, t)) = row.pop_last() {
        let t = t.rem_euclid(P);
        if t == 0 {
            continue;
        }
        if let Some(r) = &b[j] {
            for &(i, x) in r {
                *row.entry(i).or_insert(0) -= t * x;
            }
        } else {
            let (mut a, mut z, mut x, mut y) = (t, P, 1, 0);
            while z != 0 {
                let q = a / z;
                (a, z) = (z, a - q * z);
                (x, y) = (y, x - y * q);
            }
            assert_eq!(a, 1);
            b[j] = Some(
                row.into_iter()
                    .map(|(i, x0)| (i, x0 % P * x % P))
                    .filter(|&(_, q)| q != 0)
                    .collect(),
            );
            return true;
        }
    }
    false
}
fn main() {
    let mut g = [[[0; 16]; 16]; 9];
    for j in 0..16 {
        g[8][j][j] = sign(j << 1, 0);
        for i in 0..4 {
            g[i + 4 * ((j >> i) & 1)][j ^ (1 << i)][j] = sign(j, i);
        }
    }
    for i in 0..9 {
        for j in 0..9 {
            let a = mul(g[i], g[j]);
            let b = mul(g[j], g[i]);
            for l in 0..16 {
                for r in 0..16 {
                    assert_eq!(
                        a[l][r] + b[l][r],
                        if l != r {
                            0
                        } else if i == 8 && j == 8 {
                            2
                        } else if i < 8 && i ^ 4 == j {
                            1
                        } else {
                            0
                        }
                    );
                }
            }
        }
    }
    let pairs: Vec<_> = (0..9).flat_map(|j| (0..j).map(move |i| (i, j))).collect();
    let lie: Vec<_> = pairs.iter().map(|&(i, j)| comm(g[i], g[j])).collect();
    for a in &lie {
        for i in 0..16 {
            for j in 0..16 {
                assert_eq!(c(i) * a[15 - i][j], -c(j) * a[15 - j][i]);
            }
        }
    }
    let down = [(7, 8), (3, 6), (2, 5), (1, 4)];
    let mut orth = vec![g[8]];
    for i in 0..4 {
        orth.push(minus(g[i], g[i + 4]));
        orth.push(minus(g[i], minus([[0; 16]; 16], g[i + 4])));
    }
    let mut proj = vec![];
    for j in 0..9 {
        for i in 0..j {
            for k in 0..i {
                for l in 0..k {
                    proj.push(mul(mul(orth[j], orth[i]), mul(orth[k], orth[l])));
                }
            }
        }
    }
    assert_eq!(proj.len(), 126);
    for (i, x) in proj.iter().enumerate() {
        for j in 0..16 {
            for k in 0..16 {
                assert_eq!(c(j) * x[15 - j][k], c(k) * x[15 - k][j]);
            }
        }
        for (j, z) in proj[..=i].iter().enumerate() {
            let q: i64 = x
                .iter()
                .flatten()
                .zip(z.iter().flatten())
                .map(|(a, b)| a * b)
                .sum();
            assert_eq!(q, if i == j { 16 } else { 0 });
        }
    }
    for (n, spin, goal, expect) in [(6, true, [-1; 4], 2), (5, true, [-2, 0, 0, 0], 1)] {
        let ys: Vec<_> = if spin {
            (0..16).map(w).collect()
        } else {
            pairs.iter().map(|&(a, b)| plus(v(a), v(b))).collect()
        };
        let mut cols = vec![];
        for m in 0usize..65536 {
            if m.count_ones() != n {
                continue;
            }
            let s = (0..16)
                .filter(|&i| m >> i & 1 == 1)
                .fold([0; 4], |x, i| plus(x, w(15 - i)));
            for (j, &y) in ys.iter().enumerate() {
                if plus(y, s) == goal {
                    cols.push((m, j));
                }
            }
        }
        let mut piv = vec![None; cols.len()];
        let mut rank = 0;
        for step in 0..5 {
            let mut rows: BTreeMap<(usize, usize), Row> = BTreeMap::new();
            let mut add = |h: usize, m: usize, j: usize, a: i64| {
                if a != 0 {
                    *rows.entry((m, j)).or_default().entry(h).or_default() += a;
                }
            };
            if step < 4 {
                let (u, z) = down[step];
                let e = comm(g[u], g[z]);
                let mut vec_action = vec![vec![]; 9];
                for i in 0..9 {
                    let mut t = comm(e, g[i]);
                    for a in 0..9 {
                        let mut q = 0;
                        for j in 0..16 {
                            for l in 0..16 {
                                q += t[j][l] * g[a][j][l];
                            }
                        }
                        if q != 0 {
                            q /= if a == 8 { 16 } else { 8 };
                            vec_action[i].push((a, q));
                            for j in 0..16 {
                                for l in 0..16 {
                                    t[j][l] -= q * g[a][j][l];
                                }
                            }
                        }
                    }
                    assert_eq!(t, [[0; 16]; 16]);
                }
                for (h, &(m, y)) in cols.iter().enumerate() {
                    for i in 0..16 {
                        if m >> i & 1 != 0 {
                            for j in 0..16 {
                                if m >> j & 1 == 0 {
                                    let r = m ^ (1 << i);
                                    add(h, r | (1 << j), y, -e[i][j] * sign(m, i) * sign(r, j));
                                }
                            }
                        }
                    }
                    if spin {
                        for j in 0..16 {
                            add(h, m, j, e[j][y]);
                        }
                    } else {
                        let (a, b) = pairs[y];
                        for (i, l, t) in [(a, b, 1), (b, a, -1)] {
                            for &(j, q) in &vec_action[i] {
                                if j != l {
                                    let (p, r) = if j < l { (j, l) } else { (l, j) };
                                    add(
                                        h,
                                        m,
                                        r * (r - 1) / 2 + p,
                                        t * q * if j < l { 1 } else { -1 },
                                    );
                                }
                            }
                        }
                    }
                }
            } else {
                assert_eq!(rank + expect, cols.len());
                for (h, &(m, y)) in cols.iter().enumerate() {
                    for i in 0..16 {
                        if m >> i & 1 != 0 {
                            continue;
                        }
                        let b = m | (1 << i);
                        for (idx, q) in proj.iter().enumerate() {
                            add(h, b, idx, sign(m, i) * c(i) * q[15 - i][y]);
                        }
                    }
                }
            }
            for (_, r) in rows.into_iter().rev() {
                if update(&mut piv, r) {
                    rank += 1;
                }
                if rank == cols.len() {
                    break;
                }
            }
        }
        println!("complement {n} x {}, lowest {goal:?}: {} rows of pivots, including {expect} forced by forbidden contractions; nullity {}",ys.len(),rank,cols.len()-rank);
        assert_eq!(rank, cols.len());
    }
}
