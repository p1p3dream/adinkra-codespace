#[allow(dead_code)]
mod calc {
    include!("../../p05_117_transverse_restriction_20261212/regular/scalar_null_117/spin.rs");
    fn prod(a: &Ch, b: &Ch) -> Ch {
        let mut z = Ch::new();
        for (&w, &x) in a {
            for (&v, &y) in b {
                put(&mut z, add(w, v), x * y)
            }
        }
        z
    }
    fn sum(z: &mut Ch, a: &Ch, n: i64) {
        for (&w, &v) in a {
            put(z, w, v * n)
        }
    }
    pub fn go() {
        let l: Vec<W> = (0..16)
            .map(|i| std::array::from_fn(|j| 1 - 2 * (i >> j & 1)))
            .collect();
        let mut spin = Ch::new();
        for x in 0..256 {
            let mut w = [0; 4];
            for i in 0..8 {
                if x >> i & 1 == 1 {
                    w = add(w, l[2 * i])
                } else {
                    w = sub(w, l[2 * i])
                }
            }
            put(&mut spin, w.map(|a| a / 2), 1);
        }
        let v: Vec<_> = std::iter::once([0; 4])
            .chain((0..8).map(|i| {
                std::array::from_fn(|k| {
                    if i / 2 == k {
                        if i % 2 == 0 {
                            2
                        } else {
                            -2
                        }
                    } else {
                        0
                    }
                })
            }))
            .collect();
        let mut vv = v.clone();
        vv.push([0; 4]);
        let s = prod(&exterior(&vv, 3), &exterior(&vv, 0));
        assert_eq!(s, exterior(&l, 2));
        let mut four = exterior(&l, 4);
        // 770 is the traceless curvature tensor of Spin(10)
        let a = exterior(&vv, 2);
        let mut c = prod(&a, &a);
        for (&w, &m) in &a {
            put(&mut c, add(w, w), m)
        }
        for m in c.values_mut() {
            assert_eq!(*m % 2, 0);
            *m /= 2
        }
        sum(&mut c, &exterior(&vv, 4), -1);
        let mut t = prod(&exterior(&vv, 1), &exterior(&vv, 1));
        sum(&mut t, &a, -1);
        sum(&mut c, &t, -1);
        assert_eq!(size(&c), 770);
        sum(&mut four, &c, -1);
        // The smaller 672 at degree five is the third Cartan power of 16.
        let mut sym = vec![Ch::new(); 4];
        put(&mut sym[0], [0; 4], 1);
        for &a in &l {
            for k in 1..=3 {
                for (w, v) in sym[k - 1].clone() {
                    put(&mut sym[k], add(w, a), v)
                }
            }
        }
        let mut r = sym[3].clone();
        sum(&mut r, &prod(&exterior(&vv, 1), &exterior(&l, 1)), -1);
        sum(&mut r, &exterior(&l, 1), 1);
        assert_eq!(size(&r), 672);
        let mut h = vec![
            exterior(&l, 0),
            exterior(&l, 1),
            s,
            exterior(&l, 3),
            r,
            four,
            c,
        ];
        let dims = [1, 32, 120, 1120, 1344, 2100, 770];
        for i in 0..h.len() {
            if i == 1 || i == 3 || i == 4 || i == 5 {
                for x in h[i].values_mut() {
                    *x *= 2
                }
            }
            assert_eq!(size(&h[i]), dims[i]);
            h[i] = hw(prod(&spin, &h[i]));
        }
        let g: Vec<_> = (0..=8).map(|k| hw(prod(&spin, &exterior(&l, k)))).collect();
        for line in include_str!("shortlist.log").lines().take(39) {
            let words: Vec<usize> = line
                .split_whitespace()
                .map(|n| n.parse().unwrap())
                .collect();
            let mut n = words[0];
            let mut want = Ch::new();
            for (i, b) in [3, 2, 3, 2, 2, 2, 3].into_iter().enumerate() {
                sum(&mut want, &h[i], (n % b) as i64);
                n /= b
            }
            put(&mut want, [0; 4], -1);
            for d in (0..=words[2].min(8)).rev() {
                let mut bad = vec![];
                for (&w, &k) in &want {
                    let low = |j: usize| {
                        g[..j]
                            .iter()
                            .map(|a| a.get(&w).copied().unwrap_or(0))
                            .sum::<i64>()
                    };
                    let max = (0..=d + 1).map(|j| low(j) + low(d + 1 - j)).min().unwrap();
                    if k > max {
                        bad.push((w, k, max));
                    }
                }
                if !bad.is_empty() {
                    if d == words[2].min(8) {
                        println!("{} excluded by {:?}", words[0], bad[0])
                    } else {
                        println!("{} feasible d {}..{}", words[0], d + 1, words[2].min(8))
                    }
                    break;
                }
            }
        }
    }
}
fn main() {
    calc::go()
}
