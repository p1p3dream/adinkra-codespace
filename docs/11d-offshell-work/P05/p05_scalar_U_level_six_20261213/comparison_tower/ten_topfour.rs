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
        let s = [1; 4];
        let z = [3, 1, 1, 1];
        let r = [3, 3, 1, 1];
        assert_eq!([s, z, r].map(cas), [9, 18, 25]);
        traces(z, 1);
        traces(r, 2);
        for j in 2..=4 {
            assert!(spin(s).contains(&g(j)) && !spin(s).contains(&h(j)))
        }
        let mut cases = [0; 5];
        let mut seen = Set::new();
        for line in include_str!("ten_four_rank.log")
            .lines()
            .filter(|l| l.starts_with("list "))
        {
            let x = nums(line);
            let ids: [usize; 4] = std::array::from_fn(|i| x[i] as usize);
            assert!(seen.insert(ids));
            let n = a.keys[ids[0]][0];
            assert!(n >= 3);
            let mut top = R::new();
            let mut next = R::new();
            for i in ids {
                let label = a.keys[i];
                if label[0] == n {
                    add(&mut top, lift(label), 1)
                }
                if label[0] == n - 1 {
                    add(&mut next, lift(label), 1)
                }
            }
            let test = if !ids.iter().any(|&i| a.keys[i][0] == n - 1) {
                0
            } else {
                match ids {
                    [7, 4, 3, 1] => {
                        assert_eq!(top, R::from([(s, 1)]));
                        for i in [4, 3] {
                            assert!(lift(a.keys[i]).keys().all(|w| w[0] <= 2 && w[2] == 0))
                        }
                        1
                    }
                    [28, 27, 15, 8] => {
                        assert_eq!(lift(a.keys[27]), R::from([(s, 1)]));
                        assert_eq!(lift(a.keys[28]), R::from([(s, -1), (z, 1)]));
                        assert_eq!(
                            next,
                            R::from([(g(3), 1), (g(2), -1), (g(1), 1), (g(0), -1)])
                        );
                        2
                    }
                    [28, 27, 18, 17] | [29, 28, 20, 19] => {
                        for v in x[4..].chunks_exact(4) {
                            assert_eq!(v[0], v[1]);
                            assert_eq!(v[2], v[3])
                        }
                        let k = if ids[0] == 28 { 2 } else { 4 };
                        assert_eq!(top, R::from([(if k == 2 { z } else { r }, 1)]));
                        assert_eq!(next, R::from([(h(k), 1), (g(k), -1)]));
                        if k == 2 {
                            3
                        } else {
                            4
                        }
                    }
                    _ => panic!(),
                }
            };
            cases[test] += 1;
            println!("list {ids:?} n {n} test {test}");
        }
        assert_eq!(cases, [6, 1, 1, 1, 1]);
        println!("mixed equality/spinor/mixed hook/adjacent 12/adjacent 34: {cases:?}");
    }
}
fn main() {
    proof::go()
}
