use std::collections::BTreeMap as M;
type W = [i32; 4];
const P: i64 = 65521;
fn inv(x: i64) -> i64 {
    let mut t = x;
    let mut y = 1;
    let mut n = P - 2;
    while n != 0 {
        if n % 2 != 0 {
            y = y * t % P;
        }
        n /= 2;
        t = t * t % P;
    }
    y
}
fn sg(m: u32) -> i64 {
    if m.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn sgn(m: u32, i: u32) -> i64 {
    sg(m % (1 << i))
}
fn op(i: u32, h: u32) -> (u32, i64) {
    if h == 8 {
        return (i, sg(i));
    }
    let j = h % 4;
    if (i >> j & 1 == 1) != (h >= 4) {
        return (i, 0);
    }
    (i ^ 1 << j, sgn(i, j))
}
fn wt(x: u32) -> W {
    std::array::from_fn(|i| if x >> i & 1 == 1 { 1 } else { -1 })
}
fn plus(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn axis(i: u32) -> W {
    std::array::from_fn(|j| {
        if j as u32 == i {
            2
        } else if j as u32 + 4 == i {
            -2
        } else {
            0
        }
    })
}
fn weight(m: u32, f: fn(u32) -> W) -> W {
    let mut x = m;
    let mut w = [0; 4];
    while x != 0 {
        let j = x.trailing_zeros();
        x &= x - 1;
        w = plus(w, f(j))
    }
    w
}
fn dom(w: W) -> bool {
    w[3] >= 0 && w.windows(2).all(|z| z[0] >= z[1])
}
type Row = M<(u32, u32), i64>;
fn main() {
    for k in [10, 12] {
        for v in [[3, 1, 1, 1], [3, 3, 3, 3]] {
            let mut b = vec![];
            for m in 0u32..65536 {
                if m.count_ones() != k {
                    continue;
                }
                let w = weight(m, wt);
                for f in 0..16 {
                    if plus(w, wt(f)) == v {
                        b.push((m, f))
                    }
                }
            }
            let mut rows = M::<(u32, u32, u32), M<usize, i64>>::new();
            for (i, &(m, f)) in b.iter().enumerate() {
                for j in 0..4 {
                    for a in 0..=16 {
                        let x = if a == 16 {
                            f
                        } else {
                            if m >> a & 1 == 0 {
                                continue;
                            }
                            a
                        };
                        let (c, d) = op(x, if j == 3 { 8 } else { j + 5 });
                        let (z, e) = op(c, j);
                        if d * e == 0 {
                            continue;
                        }
                        let ix = if a == 16 {
                            (j, m, z)
                        } else {
                            if m >> z & 1 == 1 {
                                continue;
                            }
                            (j, m ^ (1 << a) ^ (1 << z), f)
                        };
                        *rows.entry(ix).or_default().entry(i).or_default() += d
                            * e
                            * if a == 16 {
                                1
                            } else {
                                sgn(m, a) * sgn(m ^ (1 << a), z)
                            };
                    }
                }
            }

            for h in [2, 3] {
                let mut piv = M::new();
                let mut visits = 0usize;
                for r in rows.values() {
                    push(&mut piv, &mut visits, r.clone())
                }
                let mut d = M::<(u32, u32), M<usize, i64>>::new();
                for (i, &(m, f)) in b.iter().enumerate() {
                    for mask in (0u32..512).filter(|n| n.count_ones() == h) {
                        let mut a = f;
                        let mut c = 1;
                        for u in 0..4 {
                            let l = (mask >> u) & 1;
                            let r = (mask >> (u + 4)) & 1;
                            if l + r == 1 {
                                let (z, e) = op(a, if l == 1 { u } else { u + 4 });
                                a = z;
                                c *= e
                            }
                            if l + r == 2 {
                                c *= if a >> u & 1 == 1 { 1 } else { -1 }
                            }
                        }
                        if mask >> 8 & 1 == 1 {
                            c *= sg(a)
                        }
                        let (z, e) = op(a, 0);
                        if c * e != 0 && m >> z & 1 == 0 {
                            d.entry((m | 1 << z, mask))
                                .or_default()
                                .insert(i, c * e * sgn(m, z));
                        }
                    }
                }
                let before = piv.len();
                for row in d.into_values() {
                    push(&mut piv, &mut visits, row)
                }
                println!(
                    "k{k} {v:?} G{h} n {} pre {} post {} visits {visits}",
                    b.len(),
                    b.len() - before,
                    b.len() - piv.len()
                );
                if k == 10 {
                    assert_eq!(piv.len(), b.len());
                }
            }
        }
    }
}
fn push(piv: &mut M<usize, M<usize, i64>>, visits: &mut usize, mut row: M<usize, i64>) {
    while let Some((&i, &x)) = row.first_key_value() {
        if x % P == 0 {
            row.remove(&i);
            continue;
        }
        if let Some(r) = piv.get(&i) {
            *visits += r.len();
            assert!(*visits < 200000000);
            for (&k, &y) in r {
                let z = row.entry(k).or_default();
                *z = (*z - x % P * y) % P
            }
        } else {
            let t = inv(x);
            for x in row.values_mut() {
                *x = *x % P * t % P
            }
            piv.insert(i, row);
            break;
        }
    }
}
