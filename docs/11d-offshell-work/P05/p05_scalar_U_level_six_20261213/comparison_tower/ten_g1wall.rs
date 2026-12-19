// Independent real Clifford test on the simple. Generate signs by binary Pauli words.
type Mat = Vec<Vec<i64>>;
fn sign(x: usize) -> i64 {
    1 - 2 * (x.count_ones() % 2) as i64
}
fn frame(start: usize, x: &mut Vec<(usize, usize)>) -> bool {
    if x.len() == 8 {
        return true;
    }
    for h in start..256 {
        let (a, b) = (h / 16, h % 16);
        if sign(a & b) == 1 && x.iter().all(|&(u, v)| sign(a & v) * sign(u & b) == -1) {
            x.push((a, b));
            if frame(h + 1, x) {
                return true;
            }
            x.pop();
        }
    }
    false
}
fn zero(n: usize) -> Mat {
    vec![vec![0; n]; n]
}
fn add(x: &mut Mat, y: &Mat, a: i64) {
    for (r, s) in x.iter_mut().zip(y) {
        for (u, v) in r.iter_mut().zip(s) {
            *u += a * v
        }
    }
}
fn prod(x: &Mat, y: &Mat) -> Mat {
    let mut z = zero(x.len());
    for (i, r) in x.iter().enumerate() {
        for (k, &a) in r.iter().enumerate() {
            if a != 0 {
                for (j, b) in y[k].iter().enumerate() {
                    z[i][j] += a * b
                }
            }
        }
    }
    z
}
fn id(n: usize) -> Mat {
    let mut x = zero(n);
    for i in 0..n {
        x[i][i] = 1
    }
    x
}
fn main() {
    let mut words = vec![];
    assert!(frame(1, &mut words));
    println!("generators {words:?}");
    let gs: Vec<_> = words
        .iter()
        .map(|&(a, b)| {
            let mut x = zero(16);
            for i in 0..16 {
                x[i ^ a][i] = sign(b & i)
            }
            x
        })
        .collect();
    let mut chir = id(16);
    for (i, g) in gs.iter().enumerate() {
        assert_eq!(prod(g, g), id(16));
        for h in &gs[..i] {
            let mut z = prod(g, h);
            add(&mut z, &prod(h, g), 1);
            assert_eq!(z, zero(16));
        }
        chir = prod(&chir, g);
    }
    assert_eq!(prod(&chir, &chir), id(16));

    let mut g = gs;
    g.push(chir);
    let mut total = 0;
    for i in 0..9 {
        let j = (i + 1) % 9;
        let mut rr = vec![vec![[0i64; 3]; 65536]; 1];
        let w = &mut rr[0];
        let mut e = vec![vec![zero(16); 9]; 3];
        for k in 0..512u32 {
            if k >> i & 1 != 0 || ![2, 3].contains(&k.count_ones()) {
                continue;
            }
            let mut d = id(16);
            for l in 0..9 {
                if k >> l & 1 == 1 {
                    d = prod(&d, &g[l])
                }
            }
            let z = prod(&g[i], &d);
            for t in 0..3 {
                if (t == 2) != (k.count_ones() == 3) {
                    continue;
                }
                let (a, b) = if t == 0 { (&z, &d) } else { (&d, &z) };
                for h in 0..9 {
                    add(&mut e[t][h], &prod(&prod(a, &g[h]), b), 1)
                }
                for x in 0..16 {
                    for y in 0..x {
                        for u in 0..16 {
                            for v in 0..16 {
                                w[4096 * x + 256 * y + 16 * u + v][t] +=
                                    a[x][y] * b[u][v] + a[y][u] * b[x][v] + a[u][x] * b[y][v];
                            }
                        }
                    }
                }
            }
        }
        let mut diag = [0; 3];
        let mut off = [0; 3];
        for t in 0..3 {
            diag[t] = e[t][i][0][0];
            for l in 0..16 {
                off[t] += prod(&g[i], &g[j])[0][l] * e[t][j][0][l];
            }
            for h in 0..9 {
                let z = prod(&g[i], &g[h]);
                add(&mut e[t][h], &z, if h == i { -diag[t] } else { -off[t] });
                assert_eq!(e[t][h], zero(16));
            }
        }
        let det = |r: &[i64; 3]| -> i64 {
            (0..3)
                .map(|t| {
                    r[t] * (diag[(t + 1) % 3] * off[(t + 2) % 3]
                        - diag[(t + 2) % 3] * off[(t + 1) % 3])
                })
                .sum()
        };
        let mut hits = 0;
        for x in 0..16 {
            for y in 0..x {
                for u in 0..y {
                    for v in 0..16 {
                        let r = &w[4096 * x + 256 * y + 16 * u + v];
                        if det(r) != 0 {
                            if hits == 0 {
                                println!(
                                    "axis {i} {diag:?} {off:?} read {x} {y} {u} {v} {r:?} det {}",
                                    det(r)
                                );
                            }
                            hits += 1;
                        }
                    }
                }
            }
        }
        total += hits;
    }
    println!("detected {total}");
}
