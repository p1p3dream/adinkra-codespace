mod atlas {
    include!("ten_sparse.rs");
    type B = [i64; 4];
    type Ch = M<B, i64>;
    fn sum(x: B, y: B) -> B {
        std::array::from_fn(|j| x[j] + y[j])
    }
    fn neg(x: B) -> B {
        x.map(|z| -z)
    }
    fn spin(i: usize) -> B {
        std::array::from_fn(|j| if i >> j & 1 == 0 { -1 } else { 1 })
    }
    fn head() -> M<i64, Ch> {
        let mut out = M::new();
        let h = |i| if i < 16 { 1 } else { -1 };
        for i in 0..32 {
            for j in 0..=i {
                for k in 0..=j {
                    *out.entry(h(i) + h(j) + h(k))
                        .or_insert_with(Ch::new)
                        .entry(sum(spin(i), sum(spin(j), spin(k))))
                        .or_default() += 1;
                }
            }
            for j in 0..11 {
                let v = std::array::from_fn(|d| {
                    if j == 2 * d {
                        2
                    } else if j == 2 * d + 1 {
                        -2
                    } else {
                        0
                    }
                });
                *out.entry(
                    h(i) + if j == 9 {
                        2
                    } else if j == 10 {
                        -2
                    } else {
                        0
                    },
                )
                .or_default()
                .entry(sum(spin(i), v))
                .or_default() -= 1;
            }
        }
        assert_eq!(out.values().flat_map(|m| m.values()).sum::<i64>(), 5632);
        out
    }
    fn alt(x: B) -> Ch {
        let mut a = Ch::new();
        let z = sum(x, [7, 5, 3, 1]);
        for i in 0..256usize {
            let p: [usize; 4] = std::array::from_fn(|j| (i >> (2 * j)) & 3);
            if p.iter().collect::<Set<_>>().len() != 4 {
                continue;
            }
            let e = (0..4)
                .map(|j| p[..j].iter().filter(|&&k| k > p[j]).count())
                .sum::<usize>();
            for m in 0..16 {
                a.insert(
                    std::array::from_fn(|j| z[p[j]] * spin(m)[j]),
                    if (e + m.count_ones() as usize) % 2 == 0 {
                        1
                    } else {
                        -1
                    },
                );
            }
        }
        assert_eq!(a.len(), 384);
        a
    }
    pub fn run() {
        let a = data();
        let h = head();
        let mut wedge = vec![Ch::new(); 17];
        for x in 0..65536usize {
            let v = (0..16)
                .filter(|j| x >> j & 1 != 0)
                .map(spin)
                .fold([0; 4], sum);
            *wedge[x.count_ones() as usize].entry(v).or_default() += 1;
        }
        let mut req = Set::new();
        for l in include_str!("ten_seven_signed.log")
            .lines()
            .filter(|s| s.starts_with("pending "))
        {
            let ids = nums(l);
            let m = a.keys[ids[0] as usize][0] + 8;
            for (&w, v) in &a.rows {
                if w[0] == m && ids.iter().any(|&i| v[i as usize] != 0) {
                    req.insert(w);
                }
            }
        }
        let mut heads = vec![];
        for (&h0, c) in h.iter().filter(|(&n, _)| n > 0) {
            for (&u, _) in c
                .iter()
                .filter(|(u, _)| u[3] >= 0 && u.windows(2).all(|x| x[0] >= x[1]))
            {
                let rho = alt([0; 4]);
                let d = rho
                    .iter()
                    .map(|(&r, &sg)| {
                        sg * c
                            .get(&sum(sum(u, [7, 5, 3, 1]), neg(r)))
                            .copied()
                            .unwrap_or(0)
                    })
                    .sum::<i64>();
                assert!((0..=1).contains(&d));
                if d != 0 {
                    heads.push((h0, u));
                    heads.push((-h0, u));
                }
            }
        }
        println!("head {heads:?}");
        for w in req {
            let b: B = w[1..].try_into().unwrap();
            let mut total = 0;
            let mut parts = vec![];
            for &(hh, u) in &heads {
                let k = w[0] - hh;
                if !(0..=16).contains(&k) {
                    continue;
                }
                let e = &wedge[k as usize];
                let mult = |a: B, b: B| {
                    alt(a)
                        .iter()
                        .map(|(&r, &s)| {
                            s * e
                                .get(&sum(sum(b, [7, 5, 3, 1]), neg(r)))
                                .copied()
                                .unwrap_or(0)
                        })
                        .sum::<i64>()
                };
                let d = mult(u, b);
                assert_eq!(d, mult(b, u));
                assert!(d >= 0);
                if d != 0 {
                    parts.push((k, u, d));
                    total += d;
                }
            }
            println!("peak {w:?} {total} {parts:?}");
        }
    }
}
fn main() {
    atlas::run()
}
