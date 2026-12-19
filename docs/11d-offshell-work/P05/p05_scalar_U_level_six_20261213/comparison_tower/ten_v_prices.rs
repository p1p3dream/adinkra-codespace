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
    type B = [i64; 4];
    fn adj(w: B) -> Vec<B> {
        (0..16)
            .map(|m| std::array::from_fn(|i| w[i] + 2 * (m >> i & 1) - 1))
            .filter(|y: &B| y[3] >= 0 && y.windows(2).all(|a| a[0] >= a[1]))
            .collect()
    }
    pub fn run() {
        let a = data();
        let mut all = Set::new();
        for w in a.rows.keys().filter(|w| w[0] == 14 || w[0] == 13) {
            let h = [w[1], w[2], w[3], w[4]];
            if w[0] == 14 {
                all.extend(adj(h));
            } else {
                all.insert(h);
            }
        }
        let r = |m: i64, w: B| {
            a.rows
                .get(&[m, w[0], w[1], w[2], w[3]])
                .copied()
                .unwrap_or([0; N])
        };

        let mut t = vec![];
        for i in (0..=77).chain([104]) {
            let col = [[3, 1, 1, 1], [3, 3, 1, 1], [3, 3, 3, 1]].map(|y| {
                let mut p = r(13, y)[i] - adj(y).iter().map(|&h| r(14, h)[i]).sum::<i64>();
                if y == [3, 1, 1, 1] {
                    p += r(15, [1; 4])[i] - r(16, [0; 4])[i];
                }
                p
            });
            if i == 77 || i == 104 {
                assert_eq!(col, [-1; 3]);
                continue;
            }
            if a.keys[i][0] != 5 {
                assert_eq!(col, [0; 3]);
                continue;
            }
            let [h, j, k] = col;
            let p = 7392 * h + 24992 * j + 7040 * k;
            let q = 17600 * j + 7040 * k;
            let d = dim(a.keys[i]);
            println!("key {i} {col:?} prices {p} {q} <= {d}");
            assert!(p <= d && q <= d);
            if p == d {
                t.push(i)
            }
        }
        println!("tight {:?}", t);
        let weights = [(0, 0), (1, 0), (2, 1), (3, 1)];
        let mut rows = Set::new();
        for a in 0u32..512 {
            if ![0, 1, 4].contains(&a.count_ones()) {
                continue;
            }
            let w = weights.map(|(s, t)| {
                (0u32..512)
                    .filter(|x| x.count_ones() == s && (x & 3).count_ones() == t)
                    .map(|x| {
                        let m = x ^ 3;
                        if (m.count_ones() * a.count_ones() - (m & a).count_ones()) % 2 == 0 {
                            1i64
                        } else {
                            -1
                        }
                    })
                    .sum::<i64>()
            });
            let rhs = if a == 0 { 15 } else { -1 };
            assert_eq!(4 * w[0] + w[2] + w[3], 4 * rhs);
            rows.insert((w, rhs));
        }
        println!("optional 1 rows {rows:?}");
        let mut piv = M::<usize, [i64; 4]>::new();
        for (mut r, _) in rows {
            for i in 0..4 {
                if r[i] == 0 {
                    continue;
                }
                if let Some(t) = piv.get(&i) {
                    r = std::array::from_fn(|j| t[i] * r[j] - t[j] * r[i]);
                } else {
                    piv.insert(i, r);
                    break;
                }
            }
        }
        assert_eq!(piv.len(), 4);
        for s in include_str!("ten_3333_pair.log")
            .lines()
            .filter(|s| s.contains("rank"))
        {
            assert!(s.ends_with("11"))
        }
        println!("optional 1 exact rank {}", piv.len());
    }
}
fn main() {
    audit::run()
}
