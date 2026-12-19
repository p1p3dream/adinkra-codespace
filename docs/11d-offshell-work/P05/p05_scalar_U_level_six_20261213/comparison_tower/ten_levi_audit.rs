mod read {
    include!("ten_levi_3.rs");
    fn sym(x: i64) -> i64 {
        (x + P / 2).rem_euclid(P) - P / 2
    }
    fn denom(v: &std::collections::BTreeSet<i64>) -> i64 {
        (1..3000)
            .min_by_key(|&d| v.iter().map(|x| sym(d * x).abs()).max().unwrap_or(0))
            .unwrap()
    }
    fn dec(i: u32) -> T {
        [i / 256, i / 16 % 16, i % 16]
    }
    type A = M<(u32, u32, u32), i64>;
    fn accumulate<K: Ord>(a: &mut V<K>, k: K, x: i64) {
        *a.entry(k).or_default() += x
    }
    fn work(s: &Sol, a: &A, m: u32, control: bool) -> (i64, i64) {
        let mut direct = 0;
        let mut corr = 0;
        let mut div = 1;
        for (&(w, i, q), &x) in a {
            if w == m {
                let mut j = [0, 0, q];
                j.sort();
                if dec(i) == j {
                    direct += x * if q == 0 { 3 } else { 1 };
                }
            }
        }
        for r in 0..16 {
            if m >> r & 1 != 0 {
                continue;
            }
            let h = m | 1 << r;
            let mut deriv = V::new();
            for (&(w, i, q), &x) in a {
                if w & h != w {
                    continue;
                }
                let l = (w ^ h).trailing_zeros();
                for j in 0..9 {
                    let (z, t) = op(q, j);
                    if z == l && t != 0 {
                        let [a, b, c] = dec(i);
                        let mult = if a == c {
                            1
                        } else if a == b || b == c {
                            3
                        } else {
                            6
                        };
                        accumulate(&mut deriv, 4096 * (1 + j) + i, x * t * sgn(h, l) * 6 / mult);
                    }
                }
            }
            let out: V<_> = s
                .iter()
                .map(|(&i, w)| {
                    (
                        i,
                        sym(w
                            .iter()
                            .map(|(j, &x)| x * deriv.get(j).copied().unwrap_or(0))
                            .sum()),
                    )
                })
                .filter(|v| v.1 != 0)
                .collect();
            let d = denom(&out.values().copied().collect());
            let mut row = V::new();
            let mut cross = V::new();
            for (i, x) in out {
                let [a, b, c] = dec(i);
                let v = -sym(x * d);
                if a == b {
                    accumulate(&mut cross, (9, c), v * 0);
                }
                let y = v * if a == b { 1 } else { 2 };
                if a == 0 && b == 0 && c == r {
                    corr = corr * d - y * sgn(m, r) * div / 2;
                    assert_eq!(y % 2, 0);
                    div *= d;
                }
                if b == 15 - a {
                    accumulate(&mut cross, (9, c), y * sg(a & 10))
                }
                for j in 0..9 {
                    let (t, e) = op(c, if j == 8 { 8 } else { j ^ 4 });
                    if e != 0 {
                        let mut ix = [a, b, t];
                        ix.sort();
                        accumulate(&mut row, 4096 * (1 + j) + triid(ix), 3 * y * e);
                    }
                    for (l, k) in [(a, b), (b, a)] {
                        let (t, e) = op(15 - l, j);
                        if t == c {
                            accumulate(&mut cross, (j, k), y * sg(l & 10) * e);
                        }
                    }
                }
            }
            assert!(cross.values().all(|&x| x == 0));
            if control && r == 0 {
                assert!(row.values().any(|&x| x != 0));
                println!(
                    "control polarization terms {}",
                    row.values().filter(|&&x| x != 0).count()
                );
            }
            for (i, x) in deriv {
                let [a, b, c] = dec(i % 4096);
                let mult = if a == c {
                    1
                } else if a == b || b == c {
                    3
                } else {
                    6
                };
                accumulate(&mut row, i, x * d * mult);
            }
            assert!(row.values().all(|&x| x == 0), "bad forward {h} {d}");
        }
        println!("m {m} A {direct} B {corr}/{div}");
        (direct * div + corr, div)
    }
    pub fn run() {
        let s = inverse(&mut 0);
        let h = 65535u32 ^ (1 << 8) ^ (1 << 4) ^ (1 << 2);
        let m = h ^ 1;
        let mut pos = A::new();
        for i in [0, 1, 2, 4, 8] {
            pos.insert((h ^ (1 << (15 - i)), i, 15), -sgn(h, 15 - i) * sg(i & 10));
        }
        pos.insert((m, 14, 14), sgn(h, 0));
        let (z, d) = work(&s, &pos, m, true);
        assert_eq!(z, 0);
        assert!(d > 0);
        pos.remove(&(m, 14, 14));
        assert_ne!(work(&s, &pos, m, false).0, 0);
        let b = bank();
        let scale: [i64; 3] = std::array::from_fn(|k| {
            denom(
                &b.values()
                    .flat_map(|w| w.iter().filter_map(|(&(_, i), &x)| (i == k).then_some(x)))
                    .collect(),
            )
        });
        println!("scales {scale:?}");
        let mut mat = [[0i64; 3]; 3];
        for (t, (m, j)) in [(6143u32, 145u32), (7935, 131), (8183, 273)]
            .into_iter()
            .enumerate()
        {
            let mut aa = [A::new(), A::new(), A::new()];
            for (&(w, i), f) in &b {
                if (w ^ m).count_ones() > 2 {
                    continue;
                }
                let [x, y, z] = dec(i);
                let mult = if x == z {
                    1
                } else if x == y || y == z {
                    3
                } else {
                    6
                };
                for (&(u, l), &v) in f {
                    let mut k = u;
                    let mut sign = 1;
                    for r in 0..9 {
                        if j >> r & 1 != 0 {
                            let (a, c) = op(k, r);
                            sign *= c;
                            k = a;
                        }
                    }
                    assert_eq!(spin(j, u).1, sign);
                    if sign != 0 {
                        aa[l].insert((w, i, k), mult * sign * sym(scale[l] * v));
                    }
                }
            }
            for l in 0..3 {
                let (n, d) = work(&s, &aa[l], m, false);
                mat[t][l] = ((n % P) * inv((3 * d * scale[l]) % P)).rem_euclid(P);
            }
        }
        assert_eq!(
            mat,
            [[13105, 39311, 44652], [0, 52416, 14075], [48049, 0, 32195]]
        );
        let det = |a: [[i64; 3]; 3]| {
            (0..3)
                .map(|i| {
                    a[0][i]
                        * (a[1][(i + 1) % 3] * a[2][(i + 2) % 3]
                            - a[1][(i + 2) % 3] * a[2][(i + 1) % 3])
                })
                .sum::<i64>()
                .rem_euclid(P)
        };
        let v = det(mat);
        assert_ne!(v, 0);
        for i in 0..3 {
            let mut bad = mat;
            bad[i] = [0; 3];
            assert_eq!(det(bad), 0);
        }
        println!("matched all rows {mat:?} determinant {v}");
    }
}
fn main() {
    read::run()
}
