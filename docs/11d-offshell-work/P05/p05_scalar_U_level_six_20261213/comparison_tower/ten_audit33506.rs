mod audit {
    include!("ten_sparse.rs");
    fn dim(w: W) -> i64 {
        let mut d = 1i128;
        let mut b = if w[4] > 0 { 2i128 } else { 1 };
        for j in 1..5 {
            for i in 0..j {
                let h = |r: usize| 8 - 2 * r as i128;
                let t = |r: usize| h(r) + i128::from(w[r]);
                d *= h(i).pow(2) - h(j).pow(2);
                b *= t(i).pow(2) - t(j).pow(2);
            }
        }
        assert_eq!(b % d, 0);
        (b / d).try_into().unwrap()
    }
    // Count the full interval and compare to the number of matching keys, without constructing the branch list.
    fn price(a: &Table, i: usize) -> i64 {
        let w = a.keys[i];
        let d = [w[1], w[2], w[3], w[4], w[0] % 2];
        let cnt = d.windows(2).map(|z| 1 + (z[0] - z[1]) / 2).product::<i64>();
        let mut hit = 0;
        let mut pr = 0;
        for &q in &a.keys {
            if q[0] == w[0] && (1..=4).all(|j| d[j] <= q[j] && q[j] <= d[j - 1]) {
                hit += 1;
                pr += dim(q);
            }
        }
        if cnt == hit {
            pr
        } else {
            i64::MAX / 3
        }
    }
    pub fn run() {
        let a = data();
        assert!(a.keys.windows(2).all(|z| z[0] < z[1]));
        assert!(a
            .keys
            .iter()
            .all(|w| w.iter().all(|&j| j % 2 == w[0] % 2) && w.windows(2).all(|x| x[0] >= x[1])));
        let mut pairs = M::new();
        for (j, &y) in a.keys.iter().enumerate().rev() {
            let n = y[0] + 1;
            if n < 5 {
                continue;
            }
            let u = if n % 2 == 1 { dim(y) } else { price(&a, j) };
            for (i, w) in a.keys.iter().enumerate() {
                if w[0] != n
                    || [27, 28, 42, 43].contains(&i)
                    || w[1] == n
                    || w[1] > n - 6 && y[1] <= w[1]
                {
                    continue;
                }
                let sum = price(&a, i) + u;
                if sum < 33506 {
                    pairs.insert((i, j), sum);
                }
            }
        }
        let parse = |s: &str| {
            let mut p = M::new();
            for l in s.lines().filter(|l| l.starts_with('n')) {
                let z = nums(l);
                let i = z[1] as usize;
                for chunk in nums(l.split_once(" sum ").unwrap().1).chunks_exact(2) {
                    assert!(p.insert((i, chunk[0] as usize), chunk[1]).is_none());
                }
            }
            p
        };
        let log = include_str!("ten_price33506.log");
        assert_eq!(parse(log), pairs);
        assert_ne!(parse(&log.replace("(18, 27962)", "(18, 27963)")), pairs);
        println!(
            "interval and square-difference check {} pairs, price mutation rejected",
            pairs.len()
        );
        let adj = |i: usize| {
            a.rows[&[13, 3, 3, 1, 1]][i]
                - (2..=4)
                    .map(|j| {
                        let mut w = [14, 0, 0, 0, 0];
                        w[1..=j].fill(2);
                        a.rows[&w][i]
                    })
                    .sum::<i64>()
        };

        let cost = |i: usize| dim(a.keys[i]);
        let price29 = price(&a, 29);
        assert_eq!(price29, 24992);
        for i in 17..27 {
            for j in i + 1..27 {
                if price29 + cost(i) + cost(j) < 33506 {
                    println!("ridge pair {i} {j}");
                    if i > 17 {
                        assert_eq!((i, j), (18, 21));
                    }
                }
            }
        }
        let mut only = M::new();
        for (&w, r) in &a.rows {
            if w[0] == 12 && r[17] + r[18] + r[21] != 0 {
                only.insert(w, r[17] + r[18] + r[21]);
            }
        }
        assert_eq!(only, M::from([([12, 4, 4, 0, 0], 1)]));
        let mut counts = [0; 2];
        let v = a.rows[&[13, 3, 3, 1, 1]];
        let h = a.rows[&[13, 3, 3, 3, 1]];
        for n in [7usize, 8] {
            let d = if n == 7 { 0 } else { 1 };
            let base = cost(77) + d * cost(104);
            let mut open = vec![];
            for c in 1..=if d == 0 { 1 } else { 5 } {
                for k in 1..=3 {
                    for j in 0..=6 {
                        for l in 0..=2 {
                            let mut x = [0i64; N];
                            x[77] = c;
                            x[104] = d;
                            x[44] = j;
                            x[45] = k;
                            x[46] = l;
                            let pr = base
                                + (c - 1) * cost(77)
                                + j * cost(44)
                                + k * cost(45)
                                + l * cost(46);
                            if pr >= 33506 {
                                continue;
                            }
                            let dot = |r: &Row| r.iter().zip(x).map(|(a, b)| a * b).sum::<i64>();
                            let [g2, g3, g4] = [2usize, 3, 4].map(|i| {
                                let mut w = [14, 0, 0, 0, 0];
                                w[1..=i].fill(2);
                                dot(&a.rows[&w])
                            });
                            assert!(pr + cost(48) > 33506 || j == 0);
                            if d == 0 {
                                if g2 < 2 || g3 < 2 {
                                    continue;
                                }
                            } else if g2 + g3 + g4 < 3 + 4 * c || g3 + g4 < 2 + 2 * c {
                                continue;
                            }
                            if c >= 2 {
                                assert_eq!((c, j, k, l), (2, 3, 1, 0));
                                assert!(pr + cost(43) >= 33506);
                                assert_eq!((g2, g3, g4), (5, 4, 2));
                                println!("spare {pr} {c} {j} {k} {l}");
                                continue;
                            }
                            assert!(pr + cost(48) >= 33506);
                            let rho = dot(&v) - g2 - g3 - g4;
                            assert_eq!(rho, -1 - d);
                            for i in 0..=77 {
                                if adj(i) > 0 && cost(i) + pr < 33506 {
                                    assert_eq!(i, 31);
                                    let old = dot(&h);
                                    assert_eq!(old + h[31], 1);
                                    for q in 0..=77 {
                                        if cost(q) + pr + cost(i) < 33506 {
                                            assert!(h[q] <= 0);
                                        }
                                    }
                                    open.push((pr + cost(i), i, old + h[31]));
                                }
                            }
                            counts[d as usize] += 1;
                        }
                    }
                }
            }
            println!("n{n} positive rho candidates (price,id,V3) {open:?}");
            assert_eq!(open.len(), 1);
        }
        let mut t = 0;
        let mut ok = 0;
        for m in 0u32..65536 {
            if m.count_ones() != 12 {
                continue;
            }
            for f in 0..16 {
                if (0..4).all(|i| {
                    (0..16)
                        .filter(|a| m >> a & 1 != 0)
                        .map(|a| 2 * (a >> i & 1) - 1)
                        .sum::<i32>()
                        + 2 * (f >> i & 1)
                        - 1
                        == 3
                }) {
                    t += 1;
                    if m == 65535 - 2 - 4 - 16 - 256 && f == 15 {
                        assert!(m >> 7 & 1 == 1 && m >> 15 & 1 == 1);
                        ok += 1;
                        println!("dual V3 m={m} spin={f}");
                    }
                }
            }
        }
        assert_eq!((t, ok), (11, 1));
        assert!(include_str!("six-local/end77/graph-12.log")
            .lines()
            .any(|l| l
                .starts_with("k=12 weight=[3, 3, 3, 3] slots=11 G1+lower rank=10 dual nnz=11 ")));
        println!("passed {counts:?} price 33506 rank {}", 33506i64 * 65536);
    }
}
fn main() {
    audit::run()
}
