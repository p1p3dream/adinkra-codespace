mod cert {
    include!("ten_sparse.rs");
    type P = [i128; 7];
    fn prices(a: &Table, id: [usize; 7]) -> Vec<P> {
        let m = a.keys[id[0]][0] + 8;
        let mut rr = vec![];
        for i in id {
            let at = |mut w: W| {
                w[0] += m;
                a.rows.get(&w).map_or(0, |x| i128::from(x[i]))
            };
            let s = at([0, 1, 1, 1, 1]);
            let z = at([0, 3, 1, 1, 1]);
            let w = at([0, 3, 3, 1, 1]);
            let q = at([0, 3, 3, 3, 1]);
            let r = at([0, 3, 3, 3, 3]);
            let [g0, g1, g2, g3, g4] = [
                [-1, 0, 0, 0, 0],
                [-1, 2, 0, 0, 0],
                [-1, 2, 2, 0, 0],
                [-1, 2, 2, 2, 0],
                [-1, 2, 2, 2, 2],
            ]
            .map(at);
            let [h1, h2, h3, h4] = [
                [-1, 4, 0, 0, 0],
                [-1, 4, 2, 0, 0],
                [-1, 4, 2, 2, 0],
                [-1, 4, 2, 2, 2],
            ]
            .map(at);
            let p = s + z + w + q + r;
            let mut v = vec![g4 - p, g4 - p + h1 + 2 * (h2 + h3 + h4) - 8 * z];
            let costs = [
                [0, 2 * s - g0, 0],
                [0, 2 * s - g1, 2 * (s + z) - g1 - h1],
                [0, 2 * s - g2, 2 * (s + z + w) - g2 - h2],
                [0, 2 * s - g3, 2 * (p - r) - g3 - h3],
                [0, 2 * s - g4, 2 * p - g4 - h4],
            ];
            for (ix, times) in [
                ([0, 1, 0], [1, 1, 0]),
                ([0, 4, 0], [1, 1, 0]),
                ([2, 3, 4], [1, 1, 1]),
                ([3, 4, 0], [1, 2, 0]),
                ([1, 2, 3], [1, 2, 1]),
            ] {
                if m < 11 && ix[0] == 1 {
                    continue;
                }
                for b in 0..if times[2] == 0 { 9 } else { 27 } {
                    let mut total = 2 * s;
                    for k in 0..3 {
                        total -= times[k] * costs[ix[k]][(b / [1, 3, 9][k]) % 3]
                    }
                    v.push(total)
                }
            }
            if m >= 11 {
                for c in costs[2] {
                    v.push(s - c)
                }
            }
            rr.push(v);
        }
        let mut out: Vec<P> = (0..7)
            .map(|j| std::array::from_fn(|i| i128::from(i == j)))
            .collect();
        for j in 0..rr[0].len() {
            let v = std::array::from_fn(|i| rr[i][j]);
            if !out.contains(&v) {
                out.push(v)
            }
        }
        out
    }
    fn dot(x: P, y: P) -> i128 {
        x.iter().zip(y).map(|(&a, b)| a * b).sum()
    }
    fn rays(l: &str) -> Vec<P> {
        let v = nums(l.split_once(']').unwrap().1);
        assert_eq!(v.len() % 7, 0);
        assert!(!v.is_empty());
        v.chunks(7)
            .map(|x| std::array::from_fn(|i| x[i] as i128))
            .collect()
    }
    fn id(l: &str) -> [usize; 7] {
        let v = nums(l.split(']').next().unwrap());
        assert_eq!(v.len(), 7);
        std::array::from_fn(|i| v[i] as usize)
    }

    pub fn verify() {
        let a = data();
        let rank: M<_, _> = include_str!("ten_seven_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
            .map(|s| (id(s), s))
            .collect();
        let mut pending: Set<_> = include_str!("ten_seven_pf.log")
            .lines()
            .filter(|l| l.starts_with("pending "))
            .map(id)
            .collect();
        let four: Set<_> = include_str!("ten_four_face.log")
            .lines()
            .map(|s| label(&nums(s)[2..]))
            .collect();
        let mut tally = M::new();
        for (lines, end) in [
            (include_str!("ten_seven_delta.log"), 503),
            (include_str!("ten_seven_spare.log"), 411),
        ] {
            let mut keep = Set::new();
            for l in lines.lines().take(pending.len()) {
                let key = id(l);
                assert!(pending.remove(&key));
                if l.starts_with("pending ") {
                    assert!(keep.insert(key));
                    continue;
                }
                let kind = l.split_whitespace().next().unwrap();
                let m = a.keys[key[0]][0] + 8;
                let b = prices(&a, key);
                let r = rays(rank[&key]);
                let mut mutant = false;
                let mut yes = false;
                for &x in &r {
                    let val = |w: W| {
                        a.rows.get(&w).map_or(0, |c| {
                            key.iter()
                                .zip(x)
                                .map(|(&i, z)| i128::from(c[i]) * z)
                                .sum::<i128>()
                        })
                    };
                    let t = val([10, 6, 6, 2, 0]);
                    let s = val([m, 1, 1, 1, 1]);
                    let u = |d: i64| val([m - 1, d / 1000, d / 100 % 10, d / 10 % 10, d % 10]);
                    let mut cond = 0;
                    if kind == "contrast" {
                        assert_eq!(end, 503);
                        for &w in a.rows.keys() {
                            if w[..4].iter().sum::<i64>() >= 24 {
                                assert_eq!(val(w), i128::from(four.contains(&w)) * t);
                            }
                            if w[..3].iter().sum::<i64>() >= 22
                                && w != [10, 6, 6, 2, 0]
                                && w != [8, 8, 6, 0, 0]
                                && w != [10, 6, 6, 0, 0]
                            {
                                assert_eq!(val(w), 0);
                            }
                        }
                        assert!(four.iter().all(|&w| val(w) == t));
                        assert_eq!(val([11, 5, 5, 3, 1]), t);
                        cond = 2 * val([11, 5, 5, 1, 1]) - 2 * val([10, 6, 6, 0, 0]) - 3 * t;
                    } else {
                        assert_eq!(end, 411);
                        assert!(m == 13 || m == 15 || m == 17);
                        for &w in a.rows.keys() {
                            if w[0] >= m && w != [m, 1, 1, 1, 1] || w[0] == m - 1 && w[1] > 2 {
                                assert_eq!(val(w), 0);
                            }
                        }
                        assert_eq!(u(0), u(2200));
                        assert_eq!(u(2000) + u(0), 2 * s);
                        assert_eq!(u(2222), s);
                        if kind == "ideal" {
                            assert!(m >= 15);
                            assert!(a.keys[key[1]][0] + 8 < m);
                            assert_eq!(s, x[0]);
                            if u(2000) == 0 {
                                assert_eq!(val([m - 2, 3, 3, 1, 1]), 2 * s + u(2220));
                            }
                            yes |= s > 0;
                            continue;
                        }
                        assert_eq!(kind, "swap");
                        cond = val([m - 2, 1, 1, 1, 1]) - s - u(2220);
                    }
                    let nums = nums(l.split_once(']').unwrap().1);
                    let mut z = 0;
                    let mut strict = 0;
                    let mut used = false;
                    let mut rev = 0;
                    for (k, p) in nums.chunks(2).enumerate() {
                        let i = p[0] as usize;
                        let d = i128::from(p[1]);
                        assert!(d > 0);
                        if i < 7 {
                            strict += x[i] * d;
                        }
                        if k == nums.len() / 2 - 1 {
                            // Read the final multiplier against the stated inequality directly, independent of the generator index.
                            assert!(i >= 1002 + b.len());
                            z += d * cond;
                            rev -= d * cond;
                            used = true;
                        } else {
                            assert!(kind == "contrast" || i < 7);
                            let v = d * dot(x, b[i]);
                            z += v;
                            rev += v;
                        }
                    }
                    assert!(used && z <= 0, "{l} {z}");
                    yes |= strict > 0;
                    mutant |= rev > 0;
                }
                assert!(yes);
                assert!(kind == "ideal" || mutant);
                *tally.entry(kind).or_insert(0) += 1;
            }
            assert!(pending.is_empty());
            assert_eq!(keep.len(), end);
            pending = keep;
        }
        println!(
            "{tally:?}, {} remain; every signed final-price mutation rejected",
            pending.len()
        );
    }
}
fn main() {
    cert::verify()
}
