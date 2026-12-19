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

    let mut blades = vec![];
    for k in 0..512u32 {
        let mut d = id(16);
        for l in 0..9 {
            if k >> l & 1 == 1 {
                d = prod(&d, &g[l])
            }
        }
        blades.push(d);
    }
    for k in 0..=4 {
        let target = (1usize << k) - 1;
        let mut cases = vec![];
        for a in [2usize, 3] {
            for d in 0..=a.min(k) {
                let b = a + k - 2 * d;
                let b = b.min(9 - b);
                if b != 1 {
                    cases.push((a, d, b));
                }
            }
        }
        let mut w = vec![vec![0i64; cases.len()]; 65536];
        let mut e = vec![vec![zero(16); 9]; cases.len()];
        for m in 0usize..512 {
            let Some(t) = cases.iter().position(|&(a, d, _)| {
                m.count_ones() == a as u32 && (target & m).count_ones() == d as u32
            }) else {
                continue;
            };
            let a = &blades[m];
            let b = &prod(a, &blades[target]);
            for h in 0..9 {
                add(&mut e[t][h], &prod(&prod(a, &g[h]), b), 1)
            }
            for x in 0..16 {
                for y in 0..x {
                    for u in 0..y {
                        for v in 0..16 {
                            w[4096 * x + 256 * y + 16 * u + v][t] +=
                                a[x][y] * b[u][v] + a[y][u] * b[x][v] + a[u][x] * b[y][v];
                        }
                    }
                }
            }
        }
        let mut rows = vec![];
        for h in 0..9 {
            let p = target ^ (1 << h);
            let deg = p.count_ones();
            if ![0, 2, 3].contains(&deg) {
                continue;
            }
            let m = prod(&g[h], &blades[target]);
            let mut r = vec![];
            for z in &e {
                let mut l = zero(16);
                add(&mut l, &z[h], 1);
                let y = (0..16).map(|i| m[0][i] * l[0][i]).sum::<i64>();
                add(&mut l, &m, -y);
                assert_eq!(l, zero(16));
                r.push(y)
            }
            rows.push(r)
        }
        let mut piv = vec![];
        println!("G{k} {cases:?}");
        for (t, ls) in [rows, w].into_iter().enumerate() {
            for (i, z) in ls.into_iter().enumerate() {
                if z.iter().all(|&a| a == 0) {
                    continue;
                }
                let mut r = z.clone();
                for (j, b) in &piv as &Vec<(usize, Vec<i64>)> {
                    let c = r[*j];
                    let p = b[*j];
                    for a in 0..r.len() {
                        r[a] = (r[a] * p - c * b[a]) % 1009;
                    }
                }
                if let Some(j) = r.iter().position(|x| *x != 0) {
                    println!(" {t} index {i} read {z:?}");
                    piv.push((j, r));
                }
            }
            println!("stage {t} rank {}", piv.len());
        }
    }
}
