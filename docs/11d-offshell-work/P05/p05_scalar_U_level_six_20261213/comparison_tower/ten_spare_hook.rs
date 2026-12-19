mod proof {
    include!("ten_sparse.rs");
    type B = [i64; 4];
    type R = M<B, i64>;
    fn res(y: B) -> R {
        let mut z = R::new();
        for i in (y[1]..=y[0]).step_by(2) {
            for j in (y[2]..=y[1]).step_by(2) {
                for k in (y[3]..=y[2]).step_by(2) {
                    for l in (-y[3]..=y[3]).step_by(2) {
                        z.insert([i, j, k, l], 1);
                    }
                }
            }
        }
        z
    }
    fn add(z: &mut R, y: R, n: i64) {
        for (k, v) in y {
            *z.entry(k).or_default() += v * n
        }
        z.retain(|_, x| *x != 0)
    }
    fn lift(x: W) -> R {
        let t: B = x[1..].try_into().unwrap();
        let mut left = R::from([(t, 1)]);
        let mut u = t;
        u[3] *= -1;
        left.insert(u, 1);
        let mut z = R::new();
        while let Some((&w, &n)) = left.last_key_value() {
            assert!(w[3] >= 0);
            z.insert(w, n);
            add(&mut left, res(w), -n);
        }
        z
    }
    fn g(j: usize) -> B {
        std::array::from_fn(|i| if i < j { 2 } else { 0 })
    }
    fn h(j: usize) -> B {
        let mut y = g(j);
        y[0] = 4;
        y
    }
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
    fn traces(t: B, j0: usize) {
        let mut back = 0;
        for j in j0..=4 {
            let dim = 1920 * [1, 9, 36, 84, 126][j];
            let lo = cas(g(j - 1));
            let hi = cas(g((j + 1).min(4)));
            let extra = cas(h(j));
            let possible = spin(t)
                .into_iter()
                .filter(|w| {
                    (0..4).map(|i| (w[i] - g(j)[i]).abs()).sum::<i64>() == 2
                        || (*w == g(j) && j == 4)
                })
                .collect::<Set<_>>();
            let mut expect = Set::from([g((j + 1).min(4)), h(j)]);
            if j != j0 {
                expect.insert(g(j - 1));
            }
            assert_eq!(possible, expect);
            let total = 9 * dim;
            let weighted = (5 * cas(g(j)) + 4 * (9 + cas(t))) * dim;
            let num = (total - back) * extra + lo * back - weighted;
            assert_eq!(num % (extra - hi), 0);
            let forward = num / (extra - hi);
            let hook = total - back - forward;
            assert!(forward > 0 && hook > 0);
            assert_eq!(lo * back + hi * forward + extra * hook, weighted);
            assert_ne!(
                lo * back + hi * forward + extra * hook,
                weighted - 2 * cas(g(j)) * dim
            );
            println!("1920 times norms T {t:?} grade {j}: back {back} forward/self {forward} hook {hook}");
            back = forward;
        }
    }
    pub fn go() {
        let a = data();
        let q = [3, 3, 3, 1];
        let s = [1; 4];
        let z = [3, 1, 1, 1];
        let w = [3, 3, 1, 1];
        assert_eq!(cas(q), 30);
        traces(q, 3);
        let mut counts = [0; 4];
        for l in include_str!("ten_hook_chain.log")
            .lines()
            .filter(|x| x.starts_with("open "))
        {
            let v = nums(l);
            let ids: [usize; 5] = std::array::from_fn(|i| v[i] as usize);
            let n = a.keys[ids[0]][0];
            let columns = ids.map(|i| (a.keys[i][0], lift(a.keys[i])));
            match ids[0] {
                12 | 42 | 104 => {
                    assert_eq!(columns[0].1, R::from([(g(0), 1)]));
                    assert!(a.cap[ids[0]] < 16);
                    let spare = ids.contains(&28);
                    let mut seen = false;
                    for (i, (m, r)) in columns.iter().enumerate().skip(1) {
                        assert!(*m < n);
                        if *m == n - 1 {
                            if ids[i] == 28 {
                                assert_eq!(*r, R::from([(z, 1), (s, -1)]))
                            } else {
                                assert_eq!(*r, R::from([(s, 1)]));
                                seen = true
                            }
                        } else if *m == n - 2 {
                            assert!(r.keys().all(|&x| x == g(0)
                                || x == g(1)
                                || x == g(2)
                                || (spare && x == g(3))));
                        }
                    }
                    assert!(seen);
                    counts[spare as usize] += 1;
                    println!("singlet {ids:?} Z {spare}");
                }
                30 => {
                    for (m, r) in &columns {
                        if *m == n {
                            assert!(r.keys().all(|t| [q, w, z, s].contains(t)))
                        }
                        if *m == n - 1 {
                            assert!(r.get(&g(4)).copied().unwrap_or(0) <= 0);
                        }
                    }
                    assert_eq!(
                        columns[ids.iter().position(|&x| x == 20).unwrap()].1[&g(4)],
                        -1
                    );
                    println!("diagonal G4 {ids:?}");
                    counts[2] += 1;
                }
                14 | 15 | 45 => {
                    assert_eq!(columns[0].0, columns[1].0);
                    let r = if ids[0] == 14 { 2 } else { 3 };
                    let mut t = columns[0].1.clone();
                    add(&mut t, columns[1].1.clone(), 1);
                    assert_eq!(t, R::from([(g(r), 1)]));
                    for ray in v[5..].chunks_exact(5) {
                        assert_eq!(ray[0], ray[1])
                    }
                    assert!(columns[2..].iter().all(|(m, _)| *m < n));
                    println!("open {ids:?} G{r}");
                    counts[3] += 1;
                }
                _ => panic!(),
            }
        }
        assert_eq!(counts, [3, 3, 2, 4]);
        println!("singlet, shared hook, diagonal, open: {counts:?}");
    }
}
fn main() {
    proof::go()
}
