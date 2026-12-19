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
        let n = 65537;
        for (i, &k) in a.keys.iter().enumerate() {
            if k[0] >= 7 && k[0] <= 8 && price(&a, i) < n {
                println!("branch {i} {}", price(&a, i))
            }
        }
        let b = |i: usize| dim(a.keys[i]);
        assert_eq!(
            (price(&a, 107), price(&a, 106), price(&a, 78)),
            (42944, 19392, 35520)
        );
        assert!(price(&a, 107) + price(&a, 106) + price(&a, 77) >= n);
        assert!(price(&a, 107) + price(&a, 78) >= n);
        assert!(2 * price(&a, 78) >= n);
        assert!(price(&a, 105) + price(&a, 78) + b(49) >= n);
        let mut cases = M::new();
        for mode in 0..3 {
            let d = if mode == 1 { 1 } else { 0 };
            let mut x = [0; N];
            x[78] = 1;
            x[77] = 1 + d;
            x[104] = d + if mode == 2 { 1 } else { 0 };
            x[105] = if mode == 2 { 1 } else { 0 };
            let cost = |x: &Row| x.iter().enumerate().map(|(i, &z)| z * b(i)).sum::<i64>();
            let mut z = vec![x];
            for i in (42..78)
                .rev()
                .chain(if mode == 2 { vec![105] } else { vec![] })
            {
                let mut j = 0;
                while j < z.len() {
                    let mut w = z[j];
                    j += 1;
                    if i == 105 {
                        w[104] += 1
                    }
                    w[i] += 1;
                    if cost(&w) < n {
                        z.push(w)
                    }
                }
            }
            for w in z {
                let cap = |j: usize, h: bool| {
                    let mut u = [14, 2, 0, 0, 0];
                    u[1..=j].fill(2);
                    if h {
                        u[1] = 4
                    }
                    a.rows[&u].iter().zip(w).map(|(p, q)| p * q).sum::<i64>()
                };
                let [p, q, r, t] = [1, 2, 3, 4].map(|i| cap(i, true));
                assert_eq!(r, 1);
                assert_eq!(t, 1);
                let reason = if mode == 2 {
                    0
                } else if q < 2 {
                    1
                } else if p < 1 {
                    2
                } else if mode == 0 {
                    if cap(2, false) + cap(3, false) >= 2 * w[77] {
                        let mut holes = vec![];
                        for (k, r) in &a.rows {
                            let s = r.iter().zip(w).map(|(p, q)| p * q).sum::<i64>();
                            if s >= 0 {
                                continue;
                            }
                            let price = (0..N)
                                .filter(|&i| r[i] > 0)
                                .map(|i| b(i))
                                .min()
                                .unwrap_or(n);
                            holes.push((price, *k, s));
                        }
                        holes.sort();
                        println!(
                            "left {} {:?} {:?} worst {:?}",
                            cost(&w),
                            &w[42..49],
                            [cap(1, false), cap(2, false), cap(3, false), cap(4, false)],
                            holes.last()
                        );
                        5
                    } else {
                        3
                    }
                } else {
                    assert!(cap(2, false) < 3);
                    4
                };
                *cases.entry((mode, reason)).or_insert(0) += 1;
            }
        }
        println!("(mode,cut): counts {cases:?}");
    }
}
fn main() {
    audit::run()
}
