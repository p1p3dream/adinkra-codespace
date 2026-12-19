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
    const DEN: i128 = 3628800 * 11 * 13;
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

    pub fn run() {
        for t in [
            [0, 0, 0, 0],
            [2, 0, 0, 0],
            [2, 2, 0, 0],
            [2, 2, 2, 0],
            [2; 4],
            [1; 4],
            [4, 0, 0, 0],
        ] {
            let g: Vec<_> = spin(t).into_iter().collect();
            let n = g.len();
            let b = graph(t, &g);
            let mut h = vec![];
            let mut beta = vec![];
            for i in 0..n {
                let mut v: Vec<_> = (0..n).map(|j| i128::from(i == j)).collect();
                let mut d = 1i128;
                for l in [-1, -1, -9, 7] {
                    let w: Vec<_> = (0..n)
                        .map(|j| {
                            b[j].iter().zip(&v).map(|(&p, &q)| p * q).sum::<i128>()
                                + l * v[j] * DEN * dim(g[j])
                        })
                        .collect();
                    let den: Vec<_> = (0..n).map(|j| d * DEN * dim(g[j])).collect();
                    d = (0..n)
                        .map(|j| den[j] / gcd(w[j], den[j]))
                        .fold(1, |x, y| x / gcd(x, y) * y);
                    v = (0..n)
                        .map(|j| {
                            assert_eq!(w[j] * d % den[j], 0);
                            w[j] * d / den[j]
                        })
                        .collect();
                }
                d *= 384;
                v[i] += d;
                let f = v.iter().copied().fold(d, gcd);
                d /= f;
                for x in &mut v {
                    *x /= f;
                }
                let best = *v.iter().max().unwrap();
                assert!(best > 0);
                beta.push((dim(g[i]) * d - 1) / (dim(t) * best));
                h.push((v, d));
            }
            for (i, (v, d)) in h.iter().enumerate() {
                assert_eq!(
                    v.iter().zip(&g).map(|(&q, &w)| dim(w) * q).sum::<i128>(),
                    d * dim(g[i])
                );
                for (j, (w, u)) in h.iter().enumerate() {
                    assert_eq!(dim(g[j]) * v[j] * u, dim(g[i]) * w[i] * d);
                    assert_eq!(
                        v.iter()
                            .zip(w)
                            .zip(&g)
                            .map(|((&x, &y), &k)| dim(k) * x * y)
                            .sum::<i128>(),
                        i128::from(i == j) * d * u * dim(g[i])
                    );
                }
            }
            println!("{t:?} max r {beta:?} partial transpose {h:?}");
        }
    }
}
fn main() {
    four::run()
}
