mod four {
    include!("ten_sparse.rs");
    type P = [i128; 6];
    fn dot(x: P, y: P) -> i128 {
        (0..6).map(|j| x[j] * y[j]).sum()
    }
    fn sum(x: P, y: P, t: i128) -> P {
        std::array::from_fn(|j| x[j] + t * y[j])
    }
    fn gcd(a: i128, b: i128) -> i128 {
        if b == 0 {
            a.abs()
        } else {
            gcd(b, a % b)
        }
    }
    fn prim(x: P) -> P {
        let g = x.iter().copied().fold(0, gcd).max(1);
        x.map(|i| i / g)
    }
    fn unit(j: usize) -> P {
        std::array::from_fn(|k| i128::from(j == k))
    }
    type B = [i64; 4];
    fn spin(t: B) -> Set<B> {
        (0..16)
            .map(|i| std::array::from_fn(|j| t[j] + if i >> j & 1 == 1 { 1 } else { -1 }))
            .filter(|w: &B| w[3] >= 0 && w.windows(2).all(|p| p[0] >= p[1]))
            .collect()
    }
    fn cas(w: B) -> i64 {
        let v = (0..4)
            .map(|i| w[i] * (w[i] + 14 - 4 * i as i64))
            .sum::<i64>();
        assert_eq!(v % 4, 0);
        v / 4
    }
    fn dim(w: B) -> i128 {
        let d = |v: B| {
            let mut t = 1i128;
            for i in 0..4 {
                let x = (v[i] + 7 - 2 * i as i64) as i128;
                t *= x;
                for j in 0..i {
                    let y = (v[j] + 7 - 2 * j as i64) as i128;
                    t *= y * y - x * x
                }
            }
            t
        };
        assert_eq!(d(w) % d([0; 4]), 0);
        d(w) / d([0; 4])
    }
    const DEN: i128 = 3628800;
    fn graph(t: B, g: &[B]) -> Vec<Vec<i128>> {
        let n = g.len();
        let mut b = vec![vec![0; n]; n];
        for i in 0..n {
            let mut sides = vec![];
            for j in i..n {
                if (i == j && g[i][3] > 0)
                    || (0..4).map(|k| (g[i][k] - g[j][k]).abs()).sum::<i64>() == 2
                {
                    sides.push(j)
                }
            }
            let c = |k| cas(g[k]) as i128;
            let a = 9 * dim(g[i]) * DEN - b[i].iter().sum::<i128>();
            let u = (5 * c(i) + 4 * (9 + cas(t) as i128)) * dim(g[i]) * DEN
                - (0..i).map(|j| c(j) * b[i][j]).sum::<i128>();
            if let &[j, k] = sides.as_slice() {
                let p = (u - c(k) * a) / (c(j) - c(k));
                b[i][j] = p;
                b[i][k] = a - p;
            } else if let &[j] = sides.as_slice() {
                b[i][j] = a
            } else {
                panic!("{t:?} {i} {sides:?}")
            }
            for j in sides {
                assert!(b[i][j] > 0);
                b[j][i] = b[i][j]
            }
            assert_eq!(b[i].iter().sum::<i128>(), 9 * dim(g[i]) * DEN);
            assert_eq!(
                (0..n).map(|j| b[i][j] * c(j)).sum::<i128>(),
                (5 * c(i) + 4 * (9 + cas(t) as i128)) * dim(g[i]) * DEN
            )
        }
        b
    }
    const MOD: i128 = 65521;
    fn inv(x: i128) -> i128 {
        let (mut y, mut r) = (x % MOD, 1);
        for k in 0..16 {
            if (MOD - 2) >> k & 1 == 1 {
                r = r * y % MOD
            }
            y = y * y % MOD
        }
        assert_eq!((x * r).rem_euclid(MOD), 1);
        r
    }
    fn test(b: &[Vec<i128>], g: &[B], allowed: &[usize], poly: &[i128]) -> usize {
        let n = g.len();
        let mut piv = M::<usize, Vec<i128>>::new();
        for &j in allowed {
            let mut v: Vec<_> = (0..n).map(|i| i128::from(i == j)).collect();
            for &e in poly {
                v = (0..n)
                    .map(|i| {
                        ((0..n).map(|j| b[i][j] * v[j]).sum::<i128>() % MOD * inv(dim(g[i]) * DEN)
                            - e * v[i])
                            .rem_euclid(MOD)
                    })
                    .collect()
            }
            for (&i, y) in &piv {
                let s = v[i];
                for k in 0..n {
                    v[k] = (v[k] - s * y[k]).rem_euclid(MOD)
                }
            }
            if let Some(j) = v.iter().position(|&y| y != 0) {
                let c = inv(v[j]);
                piv.insert(j, v.into_iter().map(|z| z * c % MOD).collect());
            }
        }
        piv.len()
    }
    fn name(w: B) -> i64 {
        w.into_iter().fold(0, |r, x| r * 10 + x)
    }
    pub fn run() {
        for t in [[5, 1, 1, 1], [3, 1, 1, 1]] {
            let g: Vec<_> = spin(t).into_iter().collect();
            let b = graph(t, &g);
            assert_eq!(g.len(), 8);
            for k in 0..4 {
                assert!(b[k][k + 4] > 0);
                assert!(b[k][(k + 1).min(3)] > 0);
                assert!(b[k + 4][(k + 5).min(7)] > 0);
            }
            println!(
                "top {t:?} c={} nodes {:?} norms / {DEN} {b:?}",
                cas(t),
                g.iter().map(|&x| name(x)).collect::<Vec<_>>()
            );
        }
        let a = data();
        let mut pending = 0;
        for line in include_str!("ten_neighbours.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
        {
            let k: [usize; 6] = std::array::from_fn(|j| nums(line)[j] as usize);
            if ![82, 29].contains(&k[0]) {
                println!("pending {k:?}");
                pending += 1;
                continue;
            }
            let h = a.keys[k[0]][0] + 8;
            let col = |d: i64, y: i64| {
                let w = [h - d, y / 1000, y / 100 % 10, y / 10 % 10, y % 10];
                k.map(|j| a.rows.get(&w).map_or(0, |r| r[j]))
            };
            let mut names = Set::new();
            for (w, r) in &a.rows {
                if w[0] >= h && k.iter().any(|&j| r[j] != 0) {
                    assert_eq!(w[0], h);
                    names.insert(name(w[1..].try_into().unwrap()));
                }
            }
            if k[0] == 82 {
                assert_eq!(names, Set::from([1111, 3111, 5111]));
                for i in 0..6 {
                    let x = i128::from(i == 0);
                    let z = i128::from(i == 1) - x;
                    assert_eq!(col(0, 5111)[i] as i128, x);
                    assert_eq!(col(0, 3111)[i] as i128, z);
                    for r in [0, 200, 220, 222] {
                        assert_eq!(
                            col(1, 4000 + r)[i] as i128,
                            z + x - i128::from(k[i] == 51 && r == 200 || k[i] == 57 && r == 0)
                        );
                        assert_eq!(
                            col(1, 6000 + r)[i] as i128,
                            x + i128::from(k[i] == 57 && r == 0)
                        );
                    }
                }
                println!("ladder {k:?}");
            } else {
                assert_eq!(names, Set::from([1111, 3111, 3311]));
                let v = nums(
                    include_str!("ten_six_hook.log")
                        .lines()
                        .find(|s| s.starts_with(&format!("open {k:?} ")))
                        .unwrap(),
                );
                assert!(v.len() > 6 && v.len() % 6 == 0);
                for x in v[6..].chunks_exact(6) {
                    let p = |d, n| {
                        col(d, n)
                            .into_iter()
                            .zip(x)
                            .map(|(i, &j)| i * j)
                            .sum::<i64>()
                    };
                    assert_eq!(p(0, 1111), 0);
                    let m = p(0, 3111) + p(0, 3311);
                    assert_eq!(p(1, 2220) + p(1, 4220) - 2 * m, -x[0]);
                }
                println!("cross {k:?}");
            }
        }
        assert_eq!(pending, 18);
        println!("remaining {pending}");
    }
}
fn main() {
    four::run()
}
