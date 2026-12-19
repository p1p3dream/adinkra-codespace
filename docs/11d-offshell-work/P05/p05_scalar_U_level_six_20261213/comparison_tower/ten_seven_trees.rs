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

    fn preflight(t: B, g: &[B]) -> Vec<Vec<i128>> {
        let b = graph(t, g);
        let n = g.len();
        if matches!(name(t), 2200 | 2220 | 2222 | 3311 | 3331 | 3111 | 5111) {
            let l = include_str!("ten_grid.log")
                .lines()
                .chain(include_str!("ten_ladder.log").lines())
                .find(|l| {
                    l.starts_with(&format!("graph {} ", name(t)))
                        || l.starts_with(&format!("top {t:?} "))
                })
                .unwrap();
            assert!(l.ends_with(&format!("norms / {DEN} {b:?}")));
        }
        assert_eq!(g.iter().copied().map(dim).sum::<i128>(), dim(t) * 16);
        assert_eq!(
            test(&b, g, &(0..n).collect::<Vec<_>>(), &[9, -7, 5, -3, 1]),
            0
        );
        b
    }
    fn grow(
        b: &[Vec<i128>],
        mask: usize,
        edges: u64,
        pairs: &[(usize, usize)],
        done: &mut Set<u64>,
        emit: &mut dyn FnMut(usize, u64),
    ) {
        if !done.insert(edges) {
            return;
        }
        emit(mask, edges);
        for (k, &(i, j)) in pairs.iter().enumerate() {
            if (mask >> i ^ mask >> j) & 1 != 0 {
                grow(b, mask | 1 << i | 1 << j, edges | 1 << k, pairs, done, emit)
            }
        }
    }
    pub fn run() {
        for n in [
            0, 1111, 2000, 2200, 2220, 2222, 3111, 3311, 3331, 3333, 5111,
        ] {
            let t = std::array::from_fn(|i| n / [1000, 100, 10, 1][i] % 10);
            let g: Vec<_> = spin(t).into_iter().collect();
            let b = preflight(t, &g);
            let m = g.len();
            let mut pairs = vec![];
            let mut loops = vec![];
            for i in 0..m {
                if b[i][i] > 0 {
                    loops.push(i)
                }
                for j in i + 1..m {
                    if b[i][j] > 0 {
                        pairs.push((i, j));
                    }
                }
            }
            let mut banned = Set::new();
            for mask in 1..1usize << m {
                let allowed: Vec<_> = (0..m).filter(|i| mask >> i & 1 == 0).collect();
                if test(&b, &g, &allowed, &[9, 5, -3]) == allowed.len() {
                    banned.insert(mask);
                }
            }
            // Include the additional fixed-unit test on W.
            if n == 3311 {
                let val = |x: B| 2 * (x[0] + x[1]) + x[2] + x[3];
                assert_eq!(val(t), 14);
                let mask = (0..m)
                    .filter(|&i| val(g[i]) >= 14)
                    .map(|i| 1usize << i)
                    .sum::<usize>();
                assert_eq!(mask.count_ones(), 5);
                for v in 1..1 << m {
                    if (v & mask) == mask {
                        banned.insert(v);
                    }
                }
            }
            let minimal: Vec<_> = banned
                .iter()
                .copied()
                .filter(|&v| (0..m).all(|j| !banned.contains(&(v & !(1 << j)))))
                .collect();
            println!(
                "type {n} nodes {:?} loops {loops:?} edges {pairs:?} required {minimal:?}",
                g.iter().copied().map(name).collect::<Vec<_>>()
            );
            let mut count = 0;
            for &i in &loops {
                let mut seen = Set::new();
                let mut candidates = vec![];
                grow(&b, 1 << i, 0, &pairs, &mut seen, &mut |mask, e| {
                    if banned.contains(&mask) {
                        candidates.push((e, mask))
                    }
                });
                for &(e, mask) in &candidates {
                    if candidates.iter().any(|&(p, _)| p != e && (p & e) == p) {
                        continue;
                    }
                    println!("tree {n} {i} {mask} {e}");
                    count += 1;
                }
            }
            eprintln!(
                "T{n} {} mandatory sets; {count} minimal trees",
                minimal.len()
            );
        }
        println!("11 graphs verified");
    }
}
fn main() {
    four::run()
}
