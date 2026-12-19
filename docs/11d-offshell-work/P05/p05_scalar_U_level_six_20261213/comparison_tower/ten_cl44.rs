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
    // Use (I+chir)e_i and (I-chir)e_i if chirality exchanges pairs.
    let basis = |s: i64| -> Vec<Vec<i64>> {
        let mut v = vec![];
        for j in 0..16 {
            if chir[j][j] == s {
                v.push(id(16)[j].clone())
            } else if let Some(k) = (j + 1..16).find(|&k| chir[k][j] != 0) {
                let mut z = id(16)[j].clone();
                z[k] = s * chir[k][j];
                v.push(z)
            }
        }
        assert_eq!(v.len(), 8);
        v
    };
    let l = basis(1);
    let r = basis(-1);
    let mut op = zero(256);
    let mut c = [zero(16), zero(16)];
    let mut defect = zero(256);
    let mut gen = vec![];
    for i in 0..8 {
        for j in 0..i {
            let h = prod(&gs[i], &gs[j]);
            let lift = |v: &Vec<Vec<i64>>| {
                let mut z = zero(16);
                for a in 0..8 {
                    for b in 0..a {
                        let mut t = 0;
                        let mut n = 0;
                        for k in 0..16 {
                            n += v[a][k] * v[a][k];
                            for m in 0..16 {
                                t += v[a][k] * h[k][m] * v[b][m];
                            }
                        }
                        assert_eq!(t % n, 0);
                        add(&mut z, &prod(&gs[a], &gs[b]), t / n);
                    }
                }
                z
            };
            let a = lift(&l);
            let b = lift(&r);
            add(&mut c[0], &prod(&a, &a), -1);
            add(&mut c[1], &prod(&b, &b), -1);
            let mut t = zero(256);
            for u in 0..256 {
                for v in 0..256 {
                    let x = a[u / 16][v / 16];
                    let y = b[u % 16][v % 16];
                    let p = x * y;
                    op[u][v] += p;
                    if i == 1 {
                        defect[u][v] = p;
                    }
                    t[u][v] = x * i64::from(u % 16 == v % 16) + y * i64::from(u / 16 == v / 16);
                }
            }
            gen.push(t);
        }
    }
    for mut z in c {
        add(&mut z, &id(16), -112);
        assert_eq!(z, zero(16));
    }
    let bad = |x: &Mat| gen.iter().filter(|h| prod(x, h) != prod(h, x)).count();
    let d = bad(&defect);
    assert!(d > 0);
    assert_eq!(bad(&op), 0);
    println!("28 commutators zero; one term omission breaks {d}; partial Casimirs 112/16");
    let mut q = id(256);
    let eig = [(112i64, 1), (16, 28), (-16, 35), (56, 24), (-8, 168)];
    for k in 0..5 {
        let tr: i64 = (0..256).map(|i| q[i][i]).sum();
        let want: i64 = eig
            .iter()
            .map(|&(a, m)| m * (0..k).map(|j| a - eig[j].0).product::<i64>())
            .sum();
        assert_eq!(tr, want);
        println!("Newton {k} {tr}");
        let mut v = prod(&q, &op);
        add(&mut v, &q, -eig[k].0);
        q = v;
    }
    assert_eq!(q, zero(256));
    println!("annihilator all 65536 entries zero; {eig:?}");
}
