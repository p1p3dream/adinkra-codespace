const P: i64 = 1009;
fn sign(a: u16, b: u16) -> i64 {
    let mut s = 1;
    for i in 0..9 {
        if a >> i & 1 == 1 && (b & ((1 << i) - 1)).count_ones() % 2 == 1 {
            s *= -1;
        }
    }
    s
}
fn main() {
    for removed in 0..4 {
        let mut base = std::collections::BTreeMap::<usize, Vec<i64>>::new();
        let mut insert = |mut v: Vec<i64>| {
            for i in (0..v.len()).rev() {
                if v[i] == 0 {
                    continue;
                }
                if let Some(x) = base.get(&i) {
                    let q = v[i];
                    for j in 0..=i {
                        v[j] = (v[j] - q * x[j]) % P;
                    }
                } else {
                    let inv = (1..P).find(|q| (v[i] * q).rem_euclid(P) == 1).unwrap();
                    for x in &mut v {
                        *x = *x * inv % P
                    }
                    base.insert(i, v);
                    break;
                }
            }
            base.len()
        };
        let v: Vec<_> = (0u16..512)
            .filter(|m| m.count_ones() <= 2)
            .flat_map(|m| (0..9).map(move |i| (i, m, m ^ (1 << i))))
            .collect();
        let mut n = 0;
        for a in (0u16..512)
            .rev()
            .filter(|x| x.count_ones() <= 4 && sign(*x, *x) == 1)
        {
            for i in 0..8 {
                n = insert(
                    v.iter()
                        .map(|&(j, m, _)| {
                            let q = 1u16 << j;
                            let s = sign(q, m)
                                * sign(q ^ m, a)
                                * sign(q ^ m ^ a, m)
                                * sign(q ^ a, q)
                                * sign(m, m);
                            s * (i64::from(i == j) - i64::from(i + 1 == j))
                        })
                        .collect(),
                );
            }
        }
        assert_eq!(n, 395);
        for r in 0u16..512 {
            if r.count_ones() <= 1 {
                n = insert(
                    v.iter()
                        .map(|&(i, _, s)| i64::from(s == r && i == 0))
                        .collect(),
                );
            }
        }
        assert_eq!(n, 405);
        let mut missing = |r: u16, w: &dyn Fn(usize) -> i64| {
            n = insert(
                v.iter()
                    .map(|&(i, _, s)| if s == r { w(i) } else { 0 })
                    .collect(),
            );
        };
        for r in 0u16..512 {
            let i = r.trailing_zeros() as usize;
            match (removed, r.count_ones()) {
                (0, 1) => missing(r, &|k| if i == k { 8 } else { -1 }),
                (1, 2) => missing(r, &|_| 1),
                (2, 0) => {
                    for j in 1..9 {
                        missing(r, &|k| i64::from(k == j));
                    }
                }
                (2, 2) => missing(r, &|k| if k == i { 1 } else { -1 }),
                (3, 1) | (3, 3) => {
                    let set: Vec<usize> = (0..9)
                        .filter(|&k| {
                            if r.count_ones() == 3 {
                                r >> k & 1 == 1
                            } else {
                                k != i
                            }
                        })
                        .collect();
                    for j in set.iter().skip(1) {
                        missing(r, &|k| i64::from(k == set[0]) - i64::from(k == *j));
                    }
                }
                _ => {}
            }
        }
        println!(
            "remove {} rank {n} residual {}",
            ["G1", "G2", "H1", "H2"][removed],
            16 * (414 - n)
        );
    }
}
