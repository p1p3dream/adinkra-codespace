const P: i64 = 65521;
type V = [i64; 16];
type G = [V; 16];
fn sign(t: u32) -> i64 {
    1 - 2 * (t % 2) as i64
}
fn gamma() -> [G; 9] {
    let mut g = [[[0; 16]; 16]; 9];
    for i in 0..8 {
        g[8][i][i] = 1;
        g[8][8 + i][8 + i] = -1
    }
    for a in 0..8 {
        for b in 0..8 {
            let s = if a == 0 {
                1
            } else if b == 0 {
                1
            } else if a == b {
                -1
            } else if [
                [1, 2, 3],
                [1, 4, 5],
                [1, 7, 6],
                [2, 4, 6],
                [2, 5, 7],
                [3, 4, 7],
                [3, 6, 5],
            ]
            .iter()
            .any(|q| (0..3).any(|j| q[j] == a && q[(j + 1) % 3] == b))
            {
                1
            } else {
                -1
            };
            g[a][a ^ b][8 + b] = s;
            g[a][8 + b][a ^ b] = s;
        }
    }
    for i in 0..9 {
        for j in 0..9 {
            for a in 0..16 {
                for b in 0..16 {
                    assert_eq!(
                        (0..16)
                            .map(|k| g[i][a][k] * g[j][k][b] + g[j][a][k] * g[i][k][b])
                            .sum::<i64>(),
                        if i == j && a == b { 2 } else { 0 }
                    )
                }
            }
        }
    }
    g
}
fn row(x: V, g: &[G; 9]) -> Vec<(usize, i64)> {
    let gx: [V; 9] = std::array::from_fn(|i| {
        std::array::from_fn(|a| (0..16).map(|b| g[i][a][b] * x[b]).sum::<i64>() % P)
    });
    let mut w = vec![0i64; 65536];
    for i in 0..9 {
        let t = (0..16).map(|a| x[a] * gx[i][a]).sum::<i64>() % P;
        if t == 0 {
            continue;
        }
        for j in 0..9 {
            if i == j {
                continue;
            }
            for b in 0..16 {
                for c in b + 1..16 {
                    let h = (0..16).map(|k| g[i][b][k] * g[j][k][c]).sum::<i64>();
                    if h == 0 {
                        continue;
                    }
                    for a in 0..16 {
                        if a == b || a == c {
                            continue;
                        }
                        w[(1 << a) | (1 << b) | (1 << c)] +=
                            h * t * gx[j][a] * if b < a && a < c { -1 } else { 1 };
                    }
                }
            }
        }
    }
    w.into_iter()
        .enumerate()
        .filter(|(_, z)| z % P != 0)
        .map(|(a, v)| (a, v % P))
        .collect()
}
fn cliff(i: usize, t: usize, im: i64) -> (usize, i64) {
    let h = 1usize << (i / 2);
    (
        t ^ h,
        sign((t & (h - 1)).count_ones())
            * if i % 2 == 0 {
                1
            } else if t & h == 0 {
                im
            } else {
                -im
            },
    )
}
fn apply(mut a: usize, mut t: usize, im: i64) -> (usize, i64) {
    let mut z = 1;
    while a > 0 {
        let i = a.ilog2() as usize;
        a ^= 1 << i;
        let (u, v) = cliff(i, t, im);
        t = u;
        z = z * v % P;
    }
    (t, z)
}
fn inv(x: i64) -> i64 {
    let mut u = 1;
    for j in (0..16).rev() {
        u = u * u % P;
        if (P - 2) >> j & 1 == 1 {
            u = u * x % P
        }
    }
    u
}
type R = [i64; 256];
fn add(m: &mut [R], mut r: R) -> usize {
    for i in 0..256 {
        let z = r[i] % P;
        if z == 0 {
            continue;
        }
        if m[i][i] == 0 {
            let y = inv(z);
            for k in i..256 {
                m[i][k] = r[k] * y % P;
            }
            return 1;
        }
        for k in i..256 {
            r[k] = (r[k] - z * m[i][k]) % P;
        }
    }
    0
}
fn main() {
    let g = gamma();
    let im = (1..P).find(|t| t * t % P == P - 1).unwrap();
    let mut m = vec![[0; 256]; 256];
    let mut k = 0;
    for i in 0..16 {
        for j in i + 1..16 {
            let mut x = [0; 16];
            x[i] = 1;
            x[j] = im;
            let w = row(x, &g);
            let mut d = vec![[0; 256]; 256];
            for t in 0..256 {
                for &(a, z) in &w {
                    let (u, v) = apply(a, t, im);
                    for f in [i, j] {
                        let (h, b) = cliff(f, u, im);
                        d[h][t] = (d[h][t] + v * z * b % P * x[f]) % P;
                    }
                }
            }
            let a = k;
            for r in d {
                k += add(&mut m, r);
            }
            if a != k || j == 1 {
                println!("{i} {j} w {} rank {k}", w.len());
            }
            if k == 256 {
                return;
            }
        }
    }
}
