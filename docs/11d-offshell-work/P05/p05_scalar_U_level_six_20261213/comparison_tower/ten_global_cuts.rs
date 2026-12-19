mod four {
    include!("ten_sparse.rs");
    type P = [i128; 4];
    fn dot(x: P, y: P) -> i128 {
        (0..4).map(|j| x[j] * y[j]).sum()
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
    struct Poly {
        v: Vec<P>,
        h: Vec<P>,
    }
    impl Poly {
        fn new() -> Self {
            let v: Vec<_> = (0..4).map(unit).collect();
            Self { v: v.clone(), h: v }
        }
        fn cut(&mut self, c: P) {
            let c = prim(c);
            if !self.v.iter().any(|&x| dot(x, c) < 0) {
                return;
            }
            let mut b = Set::new();
            for &x in &self.v {
                let f = dot(x, c);
                if f < 0 {
                    continue;
                }
                b.insert(x);
                if f == 0 {
                    continue;
                }
                for &y in &self.v {
                    let g = dot(y, c);
                    if g >= 0 {
                        continue;
                    }
                    // Two independent common active normals give an edge in the four-dimensional cone.
                    let mut a = None;
                    let mut edge = false;
                    for &r in &self.h {
                        if dot(r, x) == 0 && dot(r, y) == 0 {
                            if let Some(z) = a {
                                if r != z && r.map(|i| -i) != z {
                                    edge = true;
                                    break;
                                }
                            } else {
                                a = Some(r);
                            }
                        }
                    }
                    if edge {
                        let z = prim(std::array::from_fn(|j| f * y[j] - g * x[j]));
                        assert_eq!(dot(z, c), 0);
                        b.insert(z);
                    }
                }
            }
            self.v = b.into_iter().collect();
            self.h.push(c);
        }
        fn zero(&self, c: P) -> bool {
            self.v.iter().all(|&v| dot(c, v) == 0)
        }
        fn eq(&mut self, c: P) {
            self.cut(c);
            self.cut(c.map(|i| -i));
        }
        fn dead(&self) -> bool {
            (0..4).any(|i| self.zero(unit(i)))
        }
    }
    fn pf(w: W) -> i128 {
        (0..5).map(|i| (w[i] + 8 - 2 * i as i64) as i128).product()
    }
    fn below(w: W, u: W) -> bool {
        w[0] % 2 == u[0] % 2 && (0..5).all(|i| w[i] >= u[i] && (i == 4 || u[i] >= w[i + 1]))
    }
    fn scale(w: W) -> i128 {
        if w[0] % 2 == 1 {
            1581170716125
        } else {
            16605388800
        }
    }
    pub fn run() {
        let mut a = data();
        for l in include_str!("ten_integer.log").lines().skip(1) {
            let t = nums(l);
            let i = a.keys.binary_search(&label(&t)).unwrap();
            for e in t[5..].chunks(6) {
                a.pf.entry(label(e)).or_insert([0; N])[i] = e[5];
            }
        }
        let mut spec = M::<W, Vec<Vec<(i64, i64)>>>::new();
        for line in include_str!("ten_spectra.log")
            .lines()
            .chain(include_str!("ten_axes.log").lines())
        {
            let v = nums(line);
            let b = spec.entry(label(&v)).or_insert_with(|| vec![vec![]; N]);
            for e in v[5..].chunks(3) {
                b[e[0] as usize].push((e[1], e[2]));
            }
        }
        let parents: M<_, _> = spec
            .keys()
            .map(|&u| {
                (
                    u,
                    a.rows
                        .keys()
                        .copied()
                        .filter(|&w| below(w, u))
                        .collect::<Vec<_>>(),
                )
            })
            .collect();
        for (u, v, j, par, ids, required) in [
            (
                [6, 6, 4, 2, 2],
                [6, 6, 2, 2, 2],
                2,
                0,
                [7, 4, 3, 1],
                [2, -1, 0, 0],
            ),
            ([6, 4, 4, 4, 4], [4; 5], 3, 1, [27, 8, 7, 1], [1, 2, -1, 0]),
            (
                [5, 5, 5, 5, 3],
                [5, 5, 5, 5, 1],
                2,
                1,
                [28, 27, 8, 7],
                [3, 1, -1, 0],
            ),
            (
                [7, 7, 3, 3, 3],
                [7, 7, 3, 3, 1],
                2,
                1,
                [28, 27, 8, 7],
                [7, 1, -1, 0],
            ),
        ] {
            assert_ne!(pf(u), pf(v));
            assert_ne!(j, 0);
            let common = parents[&u]
                .iter()
                .copied()
                .filter(|w| below(*w, v) && w.iter().sum::<i64>() / 2 % 2 == par)
                .collect::<Vec<_>>();
            let off = |w: W| -> Row {
                std::array::from_fn(|i| {
                    spec[&w][i]
                        .iter()
                        .filter(|&&(k, _)| k != j)
                        .map(|t| t.1)
                        .sum()
                })
            };
            let x = off(u);
            let y = off(v);
            let z: Row = std::array::from_fn(|i| common.iter().map(|w| a.rows[w][i]).sum());
            let d: Row = std::array::from_fn(|i| x[i] + y[i] - z[i]);
            assert_eq!(ids.map(|i| d[i]), required);
            let neg: Vec<_> = d.iter().enumerate().filter(|t| *t.1 < 0).collect();
            println!(
                "{u:?} {v:?} slope {j} parity {par} P {} {} parents {common:?}",
                pf(u),
                pf(v)
            );
            println!(
                "negative {neg:?} selected {:?} + {:?} - {:?} = {required:?}",
                ids.map(|i| x[i]),
                ids.map(|i| y[i]),
                ids.map(|i| z[i])
            );
            println!("price {d:?}");
        }
    }
}
fn main() {
    four::run();
}
