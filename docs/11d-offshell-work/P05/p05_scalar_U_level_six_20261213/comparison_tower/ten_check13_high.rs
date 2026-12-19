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

    fn le(w: W, q: W) -> bool {
        (1..=4).all(|i| q[i] <= w[i] && (i == 4 || q[i] >= w[i + 1]))
    }
    type Key = ([i64; 4], [i64; 10]);
    fn visit(a: &Table, t: [i64; 4], i: usize, x: &mut [i64; 10], s: i64, all: &mut M<Key, i64>) {
        if i >= 17 {
            let c = dim(a.keys[i]);
            for z in 0..=(65536 - s) / c {
                x[i - 17] = z;
                visit(a, t, i - 1, x, s + z * c, all)
            }
            return;
        }
        if x.iter().sum::<i64>() == 0 {
            return;
        }
        let mut d = *x;
        for k in (0..10).rev() {
            let w = a.keys[17 + k];
            for j in 0..k {
                if le(w, a.keys[17 + j]) {
                    d[j] -= d[k]
                }
            }
        }
        let mut feeds = [0; 10];
        for k in 0..10 {
            let w = a.keys[17 + k];
            for j in 0..4 {
                if t[j] > 0 && (1..5).all(|h| (a.keys[28 + j][h] - w[h]).abs() == 1) {
                    feeds[k] |= 1 << j
                }
            }
            if d[k] < 0
                && (w[4] > 0
                    || d[k]
                        + (0..4)
                            .filter(|&j| feeds[k] >> j & 1 != 0)
                            .map(|j| t[j])
                            .sum::<i64>()
                        < 0)
            {
                return;
            }
            for j in 0..k {
                if feeds[j] == feeds[k]
                    && d[j] + d[k] < 0
                    && (1..5)
                        .map(|h| (w[h] - a.keys[17 + j][h]).abs())
                        .sum::<i64>()
                        == 2
                {
                    return;
                }
            }
        }
        assert!(all.insert((t, d), s).is_none());
    }
    pub fn run() {
        let a = data();
        let mut all = M::new();
        for i in 27..=31 {
            println!("key {i} branch {}", price(&a, i))
        }
        for n in 1..3 {
            for h in 0..=2 {
                for w in 0..=2 {
                    for z in 0..=7 {
                        let t = if n == 1 { [z, w, h, 0] } else { [z, w, 0, h] };
                        if w + h == 0 || n == 2 && h == 0 {
                            continue;
                        }
                        let s = (0..4).map(|i| t[i] * price(&a, 28 + i)).sum::<i64>();
                        if s < 65537 {
                            visit(&a, t, 26, &mut [0; 10], s, &mut all)
                        }
                    }
                }
            }
        }
        assert!(price(&a, 30) + price(&a, 31) > 65536);
        let mut cnt = M::new();
        for l in include_str!("ten_upper13.log").lines() {
            let v = nums(l);
            assert_eq!(v.len(), 25);
            let t: [i64; 4] = v[..4].try_into().unwrap();
            let d: [i64; 10] = v[4..14].try_into().unwrap();
            let s = v[14];
            let x = &v[15..];
            assert_eq!(all.remove(&(t, d)), Some(s));
            let [z, w, h, l] = t;
            let tag = if l != 0 {
                assert!(l == 1 && h == 0 && d[6] == 0 && d[8] == 0);
                if d[9] == 0 {
                    "V4 middle"
                } else {
                    assert!(d[9] == 1 && w + z == 0 && d[3] == 0 && s >= 61050);
                    "V4 ends"
                }
            } else if h != 0 {
                assert!(h == 1 && w == 0 && d[6] == 0 && d[8] == 0);
                match (d[5], d[7]) {
                    (0, 0) => "V3 middle",
                    (1, 0) | (0, 1) => {
                        assert!(z == 0 && d[2] == 0 && d[3] == 0 && s >= 63371);
                        "V3 exception"
                    }
                    _ => panic!(),
                }
            } else if s >= 46981 {
                "W outside"
            } else {
                assert_eq!(w, 1);
                assert_eq!(d[6], 0);
                if d[5] != 0 {
                    let r = &a.rows[&[8, 8, 8, 0, 0]];
                    let val = r[29]
                        + r[28]
                        + z * (r[28] + r[27])
                        + x.iter()
                            .enumerate()
                            .map(|(i, n)| r[17 + i] * n)
                            .sum::<i64>();
                    assert!(val < 0 && r[27] == 0 && r[..17].iter().all(|&a| a <= 0));
                    "W negative"
                } else if z == 0 {
                    if d[4] > 0 && d[3] > 0 {
                        assert!(s + dim(a.keys[16]) >= 46981 && x[3] > x[6] - x[8] + x[9]);
                        "W G4 deficit"
                    } else {
                        assert!(d[4] == 0 || d[3] == 0);
                        "W pure"
                    }
                } else if d[2] < 0 {
                    assert!(d[4] == 0);
                    "WZ H3 deficit"
                } else if d[4] == 0 || d[2] == 0 {
                    assert!(d[3] == 0);
                    "WZ tight"
                } else {
                    assert!(
                        x[2] > x[3] + x[5] - x[6] - x[7] + x[8]
                            && s + dim(a.keys[15]) >= 46981
                            && s + dim(a.keys[16]) >= 46981
                            && d[3] == 0
                            && x[3] == 0
                            && x[6] == 0
                            && x[8] == 0
                            && x[9] == 0
                    );
                    "WZ G3 deficit"
                }
            };
            *cnt.entry(tag).or_insert(0) += 1;
        }
        assert!(all.is_empty());
        println!("{cnt:?}");
        let b = [
            [2, 88, 0, 0, 0],
            [12, 3, 75, 0, 0],
            [0, 25, 5, 60, 0],
            [0, 0, 40, 10, 40],
            [0, 0, 0, 60, 30],
        ];
        let dim = [126, 924, 2772, 4158, 2772];
        let c = [20, 30, 38, 44, 48];
        for i in 0..5 {
            assert_eq!(b[i].iter().sum::<i64>(), 90);
            assert_eq!(
                (0..5).map(|j| b[i][j] * c[j]).sum::<i64>(),
                10 * (5 * c[i] + 168)
            );
            for j in 0..5 {
                assert_eq!(b[i][j] * dim[i], b[j][i] * dim[j]);
            }
        }
        for i in [0, 4] {
            let mut x = [0; 5];
            x[i] = 1;
            for a in [9, 5, -3] {
                x = std::array::from_fn(|j| {
                    (0..5).map(|k| b[j][k] * x[k]).sum::<i64>() - 10 * a * x[j]
                })
            }
            assert!(x[4 - i] == 0 && x[i] != 0);
            println!("cubic endpoint {i}: {} / 1000", x[i])
        }
    }
}
fn main() {
    audit::run()
}
