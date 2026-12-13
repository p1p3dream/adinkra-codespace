use std::fs;
const MODES: [usize; 8] = [0, 1, 2, 4, 8, 3, 5, 6];
const SIGN: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
fn act(a: usize, m: usize) -> (usize, i64) {
    let mut lower = 0;
    for (i, &c) in MODES.iter().enumerate() {
        let occupied = (m >> i) & 1;
        if a == c || a + c == 15 {
            let phase = if lower % 2 == 0 { 1 } else { -1 };
            let coef = if a == c {
                (1 - occupied) as i64
            } else {
                2 * SIGN[c] * occupied as i64
            };
            return (m ^ (1 << i), coef * phase);
        }
        lower += occupied;
    }
    unreachable!()
}
fn gcdinv(a: i64, p: i64) -> i64 {
    let (mut x, mut y, mut s, mut t) = (a, p, 1, 0);
    while y != 0 {
        let q = x / y;
        (x, y) = (y, x - y * q);
        (s, t) = (t, s - t * q);
    }
    assert_eq!(x, 1);
    s.rem_euclid(p)
}
fn rank(mut rows: Vec<Vec<i64>>, p: i64) -> usize {
    let mut r = 0;
    for i in (0..rows[0].len()).rev() {
        if let Some(a) = (r..rows.len())
            .rev()
            .find(|&k| rows[k][i].rem_euclid(p) != 0)
        {
            rows.swap(r, a);
            let inv = gcdinv(rows[r][i].rem_euclid(p), p);
            for k in r + 1..rows.len() {
                let z = (rows[k][i] * inv).rem_euclid(p);
                for j in 0..=i {
                    rows[k][j] = (rows[k][j] - z * rows[r][j]).rem_euclid(p);
                }
            }
            r += 1;
        }
    }
    r
}
fn main() {
    let raw = fs::read(std::env::args().nth(1).unwrap()).unwrap();
    let mut it = raw[72..]
        .chunks_exact(2)
        .take(11 * 1024)
        .map(|q| i16::from_le_bytes([q[0], q[1]]) as i64);
    let mut g = vec![[[0; 32]; 32]; 11];
    for b in &mut g {
        for row in b {
            for x in row {
                *x = it.next().unwrap();
            }
        }
    }
    let mut x = [0; 256];
    for (i, v) in [
        (15, 2),
        (40, -4),
        (68, 4),
        (125, 1),
        (130, -4),
        (187, -1),
        (215, 1),
        (240, -2),
    ] {
        x[i] = v;
    }
    let mut form = 0;
    for i in 0usize..256 {
        let k = i.count_ones();
        if x[i] != 0 {
            assert_eq!(k % 2, 0);
            let reversal = if (k * (k - 1) / 2) % 2 == 0 { 1 } else { -1 };
            let parity = if (0..8).filter(|j| i >> j & 1 != 0).sum::<usize>() % 2 == 0 {
                1
            } else {
                -1
            };
            let shuffle = parity * reversal;
            form += x[i] * x[i ^ 255] * reversal * shuffle;
        }
    }
    assert_ne!(form, 0);
    let mut stab = vec![vec![]; 16];
    let mut image = vec![vec![]; 256];
    let mut checks = 0;
    // An orthogonal basis, including both signs of each hyperbolic pair.
    let mut basis = vec![vec![(0, 1)]];
    for j in 2..6 {
        for sign in [-1, 1] {
            basis.push(vec![(j, 1), (j + 5, sign)]);
        }
    }
    for a in 0..9 {
        for b in a + 1..9 {
            let mut m = [[0; 16]; 16];
            for &(i, c) in &basis[a] {
                for &(j, d) in &basis[b] {
                    for r in 0..16 {
                        for s in 0..16 {
                            m[r][s] +=
                                c * d * (0..32).map(|k| g[i][r][k] * g[j][k][s]).sum::<i64>();
                        }
                    }
                }
            }
            // Lift 2M solely by its charge commutators. Fix the scalar by the full trace.
            let mut l = vec![[0i64; 256]; 256];
            for i in 0..8 {
                for j in i + 1..8 {
                    l[0][(1 << i) | (1 << j)] = -m[MODES[j]][15 - MODES[i]] * SIGN[MODES[i]];
                }
            }
            for u in 1usize..256 {
                let j = u.trailing_zeros() as usize;
                let a = MODES[j];
                let t = u ^ (1 << j);
                for w in 0..256 {
                    let (z, k) = act(a, w);
                    l[u][z] += l[t][w] * k;
                }
                for w in 0..16 {
                    let (z, k) = act(w, t);
                    l[u][z] += 2 * m[w][a] * k;
                }
            }
            let tr: i64 = (0..256).map(|u| l[u][u]).sum();
            assert_eq!(tr % 256, 0);
            for u in 0..256 {
                l[u][u] -= tr / 256;
            }
            for u in 0..256 {
                for i in 0..16 {
                    let (y, h) = act(i, u);
                    let mut v = [0; 256];
                    for k in 0..256 {
                        let (z, r) = act(i, k);
                        v[z] += l[u][k] * r;
                    }
                    for k in 0..16 {
                        let (z, r) = act(k, u);
                        v[z] += 2 * m[k][i] * r;
                    }
                    for z in 0..256 {
                        assert_eq!(h * l[y][z], v[z]);
                    }
                    checks += 1;
                }
            }
            for k in 0..256 {
                image[k].push((0..256).map(|u| l[u][k] * x[u]).sum());
            }
            if a != 0 {
                for k in 0..16 {
                    stab[k].push(m[k][0] + m[k][15]);
                }
            }
        }
    }
    let little: Vec<Vec<i64>> = image.iter().map(|r| r[8..].to_vec()).collect();
    let joined: Vec<_> = stab.iter().chain(&little).cloned().collect();
    let mut line = image.clone();
    for k in 0..256 {
        line[k].push(x[k]);
    }
    for p in [65521, 65537] {
        let r = [
            rank(stab.clone(), p),
            rank(little.clone(), p),
            rank(joined.clone(), p),
            rank(image.clone(), p),
            rank(line.clone(), p),
        ];
        assert_eq!(r, [7, 7, 7, 15, 16]);
        println!(
            "p={p} ranks (spinor, line vector in D4, stack, line vector in B4, augmented)={r:?}"
        );
    }
    println!("integer intertwining equations={checks}, nonzero reversal form={form}");
}
