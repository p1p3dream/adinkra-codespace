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
                if sum < 40000 {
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
        let log = include_str!("ten_price40000.log");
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
        let mut v = vec![];
        for (i, &w) in a.keys.iter().enumerate() {
            if w[0] <= 7 && adj(i) > 0 {
                v.push((dim(w), i, adj(i)));
            }
        }
        v.sort();
        assert!(v[0].0 >= 10560);
        println!("rho positives {v:?}");
        assert_eq!((adj(77), adj(104)), (-1, -1));

        let cost = |i: usize| dim(a.keys[i]);
        let dot = |w: W, x: &Row| a.rows[&w].iter().zip(x).map(|(a, b)| a * b).sum::<i64>();
        // exhaust high strings by bounded breadth-first sums in reverse index order
        let mut rows = M::new();
        let mut counts = [0; 7];
        for (b, base) in [vec![28, 29], vec![27, 28, 28, 29], vec![30, 31]]
            .iter()
            .enumerate()
        {
            let mut x = [0; N];
            for &i in base {
                x[i] += 1;
            }
            let mut q = vec![(base.iter().map(|&i| cost(i)).sum::<i64>(), x)];
            for i in (17..27).rev() {
                let mut j = 0;
                while j < q.len() {
                    let (p, mut z) = q[j];
                    j += 1;
                    if p + cost(i) < 40000 {
                        z[i] += 1;
                        q.push((p + cost(i), z))
                    }
                }
            }
            for (p, mut x) in q {
                if x[17..27].iter().all(|&z| z == 0) {
                    continue;
                }
                let h = [4000, 4200, 4220, 4222, 4400, 4420, 4422, 4440, 4442, 4444]
                    .map(|v| dot([12, 4, v / 100 % 10, v / 10 % 10, v % 10], &x));
                if h.iter().any(|&z| z < 0) {
                    continue;
                }
                let mut z = vec![b as i64];
                z.extend(&x[17..27]);
                z.extend(h);
                z.push(p);
                assert!(rows.insert(z, ()).is_none());
                let [_, a1, a2, a3, a4, a5, a6, _, a8, a9] = h;
                let i = if b == 2 {
                    if x[26] > 0 {
                        assert!(dot([10, 6, 6, 6, 2], &x) < 0);
                        assert!((0..N)
                            .all(|i| p + cost(i) >= 40000 || a.rows[&[10, 6, 6, 6, 2]][i] <= 0));
                        0
                    } else {
                        assert_eq!([a3, a6, a8, a9], [1; 4]);
                        1
                    }
                } else if b == 1 {
                    if a1 + a2 < 4 {
                        2
                    } else {
                        assert_eq!([a3, a4, a5, a6], [2, 1, 1, 1]);
                        3
                    }
                } else if x[23] > 0 {
                    assert!(dot([10, 6, 6, 4, 0], &x) < 0);
                    assert!(
                        (0..N).all(|i| p + cost(i) >= 40000 || a.rows[&[10, 6, 6, 4, 0]][i] <= 0)
                    );
                    0
                } else if a3 < 1
                    || a6 < 1
                    || a1 + a2 < 2
                    || a1 + a4 < 2
                    || a2 + a3 < 2
                    || a2 + a5 < 2
                    || a3 + a6 < 2
                    || a4 + a5 < 2
                    || a5 + a6 < 2
                {
                    2
                } else if x[19] > 0 && (x[20] > 0 || x[21] > 0) {
                    assert!(p + cost(16) >= 40000);
                    let e = |j: usize| {
                        let mut w = [12, 0, 0, 0, 0];
                        w[1..=j].fill(2);
                        dot(w, &x) - 1
                    };
                    if x[20] > 0 {
                        assert!(e(4) < 0)
                    } else {
                        assert_eq!(a1, 0);
                        assert_eq!([e(2), e(3), e(4)], [1, -1, 0]);
                        assert!(p + cost(15) + cost(14) >= 40000);
                        assert!(p + cost(15) + cost(27) >= 40000);
                        x[15] += 1;
                        assert_eq!(dot([12, 2, 2, 0, 0], &x), 1)
                    }
                    4
                } else {
                    assert_eq!([a3, a5, a6], [1; 3]);
                    if a4 == 1 {
                        5
                    } else {
                        assert!(a4 > 1);
                        assert_eq!(a2, 1);
                        6
                    }
                };
                counts[i] += 1;
            }
        }
        let l = include_str!("ten_high5.log");
        assert_eq!(rows.len(), l.lines().count());
        for s in l.lines() {
            rows.remove(&nums(s)).unwrap();
        }
        assert!(rows.is_empty());
        println!("height13 profile partition {counts:?}");
        let useful = (0..=77)
            .filter(|&i| {
                cost(i) < 40000
                    && (adj(i) != 0
                        || [2, 3, 4].iter().any(|&j| {
                            let mut w = [14, 0, 0, 0, 0];
                            w[1..=j].fill(2);
                            a.rows[&w][i] != 0
                        })
                        || a.rows[&[13, 3, 3, 3, 1]][i] != 0)
            })
            .collect::<Vec<_>>();
        println!("chargeable indices {useful:?}");
        for d in 0..2 {
            let mut x = [0; N];
            x[104] = d;
            x[77] = 1;
            let mut q = vec![(cost(77) + d * cost(104), x)];
            for &i in &useful {
                if i == 77 && d == 0 {
                    continue;
                }
                let mut j = 0;
                while j < q.len() {
                    let (p, mut z) = q[j];
                    j += 1;
                    if p + cost(i) < 40000 {
                        z[i] += 1;
                        q.push((p + cost(i), z))
                    }
                }
            }
            let mut ct = [0; 3];
            for (p, x) in q {
                let [g, h, k] = [2, 3, 4].map(|j| {
                    let mut w = [14, 0, 0, 0, 0];
                    w[1..=j].fill(2);
                    dot(w, &x)
                });
                let c = x[77];
                if d == 0 {
                    if g < 2 || h < 2 || k < 1 {
                        continue;
                    }
                } else if g + h + k < 3 + 4 * c || h + k < 2 + 2 * c {
                    continue;
                }
                if c == 2 {
                    assert!(h == 3 || (h == 4 && k == 2), "p={p} {g} {h} {k}");
                    println!("spare price {p} g234 {g} {h} {k}");
                    ct[0] += 1;
                    continue;
                }
                assert_eq!(c, 1);
                let rho = dot([13, 3, 3, 1, 1], &x) - g - h - k;
                if rho < -d {
                    continue;
                }
                if dot([13, 3, 3, 3, 1], &x) < 2 {
                    ct[1] += 1;
                    continue;
                }
                let w = [8, 6, 6, 0, 0];
                assert!(dot(w, &x) < 0, "{p} {rho}");
                assert!((0..N).all(|i| p + cost(i) >= 40000 || a.rows[&w][i] <= 0));
                ct[2] += 1;
            }
            println!("d={d} counts [spare,V3,negative] {ct:?}");
        }
        for tag in [7, 8, 9] {
            assert!(include_str!("ten_17_dual.log")
                .contains(&format!("[3, 1, 1, 1] [{tag}] rank 13/13 exact []")));
        }
        println!("passed rank {}", 40000i64 * 65536);
    }
}
fn main() {
    audit::run()
}
