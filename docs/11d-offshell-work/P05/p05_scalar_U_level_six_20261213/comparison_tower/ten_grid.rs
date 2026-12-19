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
        let a = data();
        let mut counts = [0; 3];
        let mut checked = Set::new();
        for l in include_str!("ten_six_verify.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
        {
            let ids: [usize; 6] = nums(l)
                .into_iter()
                .map(|v| v as usize)
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            let h = a.keys[ids[0]][0] + 8;
            let row = |w: W| ids.map(|i| a.rows.get(&w).map_or(0, |v| v[i] as i128));
            let v = nums(
                include_str!("ten_six_hook.log")
                    .lines()
                    .find(|s| s.starts_with(&format!("open {ids:?} ")))
                    .unwrap(),
            );
            let mut rays: Vec<P> = v[6..]
                .chunks_exact(6)
                .map(|q| std::array::from_fn(|i| i128::from(q[i])))
                .collect();
            let tops: Vec<_> = a
                .rows
                .keys()
                .copied()
                .filter(|&w| w[0] == h && rays.iter().any(|&x| dot(row(w), x) != 0))
                .collect();
            if tops.len() != 1
                || !matches!(
                    name(tops[0][1..].try_into().unwrap()),
                    3311 | 3331 | 2222 | 2220 | 2200
                )
            {
                counts[0] += 1;
                println!("pending {ids:?}");
                continue;
            }
            let t: B = tops[0][1..].try_into().unwrap();
            let mut g: Vec<B> = spin(t).into_iter().collect();
            g.sort();
            let b = graph(t, &g);
            let n = g.len();
            if checked.insert(t) {
                let all: Vec<_> = (0..n).collect();
                assert_eq!(test(&b, &g, &all, &[9, -7, 5, -3, 1]), 0);
                println!(
                    "graph {} {:?} norms / {DEN} {b:?}",
                    name(t),
                    g.iter().map(|&w| name(w)).collect::<Vec<_>>()
                );
            }
            let d: Vec<_> = g
                .iter()
                .map(|&[p, q, r, s]| sum(row([h - 1, p, q, r, s]), row(tops[0]), -1))
                .collect();
            for i in 0..n {
                for j in i..n {
                    if b[i][j] == 0 {
                        continue;
                    }
                    let f = sum(d[i], d[j], 1);
                    if rays.iter().all(|&v| dot(v, f) >= 0) {
                        continue;
                    }
                    let mut next = Set::new();
                    for &x in &rays {
                        let u = dot(x, f);
                        if u < 0 {
                            continue;
                        }
                        next.insert(x);
                        if u == 0 {
                            continue;
                        }
                        for &y in &rays {
                            let v = dot(y, f);
                            if v < 0 {
                                next.insert(prim(std::array::from_fn(|k| u * y[k] - v * x[k])));
                            }
                        }
                    }
                    rays = next.into_iter().collect();
                    assert!(rays.len() < 20000);
                }
            }
            if (0..6).any(|i| rays.iter().all(|x| x[i] == 0)) {
                counts[1] += 1;
                println!("pair {ids:?}");
                continue;
            }
            let zero = |i: usize| rays.iter().all(|&x| dot(x, d[i]) == 0);
            let mut core: Set<_> = (0..n).filter(|&i| zero(i) && b[i][i] > 0).take(1).collect();
            loop {
                let old = core.len();
                for j in 0..n {
                    if zero(j) && core.iter().any(|&i| b[i][j] > 0) {
                        core.insert(j);
                    }
                }
                if old == core.len() {
                    break;
                }
            }
            let left: Vec<_> = (0..n).filter(|i| !core.contains(i)).collect();
            let r = test(&b, &g, &left, &[9, 5, -3]);
            let cut = r == left.len();
            counts[if cut { 2 } else { 0 }] += 1;
            println!(
                "{} {ids:?} top {} residual {:?} rank {r}",
                if cut { "profile" } else { "pending" },
                name(t),
                left.iter().map(|&i| name(g[i])).collect::<Vec<_>>()
            );
        }
        println!("pending pair profile {counts:?}");
    }
}
fn main() {
    four::run()
}
