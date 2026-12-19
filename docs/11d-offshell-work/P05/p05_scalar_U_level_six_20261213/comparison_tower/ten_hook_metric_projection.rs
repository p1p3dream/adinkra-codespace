use std::collections::BTreeMap as M;
type W = [i32; 4];
const P: i64 = 1009;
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
fn main() {
    for v in [[3, 1, 1, 1], [3, 3, 3, 3]] {
        let mut b = vec![];
        for m in 0u32..65536 {
            if m.count_ones() != 10 {
                continue;
            }
            for f in 0..16 {
                for l in 0..10 {
                    if plus(plus(weight(m, wt), wt(f)), axis(l)) == v {
                        b.push((m, f, l))
                    }
                }
            }
        }
        b.sort_by_key(|&(m, f, l)| (l, f, m));
        let mut rows = M::<(u32, u32, u32, u32), M<usize, i64>>::new();
        for (i, &(m, f, l)) in b.iter().enumerate() {
            if l < 9 {
                let (x, d) = op(f, l);
                if d != 0 {
                    rows.entry((4, m, x, 9)).or_default().insert(i, d);
                }
            }
            for j in 0..4 {
                for (a, z, d) in if j == 3 {
                    [(8, 3, 2), (7, 8, -1)]
                } else {
                    [(j + 1, j, 1), (j + 4, j + 5, -1)]
                } {
                    if l == a {
                        rows.entry((j, m, f, z)).or_default().insert(i, d);
                    }
                }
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
                        (j, m, z, l)
                    } else {
                        if m >> z & 1 == 1 {
                            continue;
                        }
                        (j, m ^ (1 << a) ^ (1 << z), f, l)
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
        let mut piv = M::<usize, M<usize, i64>>::new();
        let mut visits = 0usize;
        for row in rows.into_values().rev() {
            push(&mut piv, &mut visits, row)
        }
        let free: Vec<_> = (0..b.len()).filter(|i| !piv.contains_key(i)).collect();
        let mut base = vec![];
        for &j in &free {
            let mut z = vec![0; b.len()];
            z[j] = 1;
            for (&i, row) in piv.iter().rev() {
                z[i] = -row.iter().map(|(&u, &x)| x * z[u]).sum::<i64>() % P;
            }
            base.push(z);
        }
        println!(
            "{v:?} cols {} highest {} visits {visits}",
            b.len(),
            base.len()
        );

        for short in [true] {
            let mut p = M::new();
            if !short {
                for (i, &(_, _, l)) in b.iter().enumerate() {
                    if l == 9 {
                        push(
                            &mut p,
                            &mut visits,
                            base.iter().enumerate().map(|(j, t)| (j, t[i])).collect(),
                        )
                    }
                }
            }
            for case in if short { vec![1, 2, 0] } else { vec![3, -3] } {
                let mut rows = M::<_, M<usize, i64>>::new();
                for (i, &(m, f, l)) in b.iter().enumerate() {
                    for t in 1u32..512 {
                        if t.count_ones() != if case == 0 { 4 } else { i32::abs(case) as u32 }
                            || t & (t >> 4) & 15 != 0
                        {
                            continue;
                        }
                        let mut coeff = 1;
                        let mut blade = t;
                        if case != 0 {
                            if l >= 8 || t >> (l ^ 4) & 1 == 0 {
                                continue;
                            }
                        } else if l < 9 {
                            let u = if l == 8 { 8 } else { l ^ 4 };
                            if t >> u & 1 == 0 {
                                continue;
                            }
                            coeff = sgn(t, u) * if u == 8 { 2 } else { 1 };
                            blade ^= 1 << u;
                        }
                        // Use the bilinear on the first input instead of applying the blade to the final spinor.
                        for slot in 0..16 {
                            if (m >> slot) & 1 != u32::from(case < 0) {
                                continue;
                            }
                            let mut y = slot;
                            let mut x = coeff * sgn(m, slot);
                            if case > -1 {
                                let (a, d) = op(15 - slot, 0);
                                x *= d * sg(slot & 10);
                                y = a;
                            }
                            if x == 0 {
                                continue;
                            }
                            for axis in 0..9 {
                                if blade >> axis & 1 != 0 {
                                    let (a, d) = op(y, axis);
                                    y = a;
                                    x *= d;
                                }
                            }
                            if x != 0 && f + y == 15 {
                                let row = rows
                                    .entry((t, m ^ (1 << slot), if case == 0 { 9 } else { l }))
                                    .or_default();
                                for (j, z) in base.iter().enumerate() {
                                    *row.entry(j).or_default() += x * sg(y & 10) * z[i];
                                }
                            }
                        }
                    }
                }
                for row in rows.into_values().rev() {
                    push(&mut p, &mut visits, row)
                }
                println!(
                    "short {short} probe {case} null {} visits {visits}",
                    base.len() - p.len()
                );
            }
            assert_eq!(base.len() - p.len(), usize::from(v[1] == 1));
            if v[1] == 1 {
                let j = (0..base.len()).find(|i| !p.contains_key(i)).unwrap();
                let mut coeff = vec![0; base.len()];
                coeff[j] = 1;
                for (&i, row) in p.iter().rev() {
                    coeff[i] = -row.iter().map(|(&a, &x)| x * coeff[a]).sum::<i64>() % P;
                }
                let mut surviving = 0;
                for (k, &(_, _, l)) in b.iter().enumerate() {
                    let x = base.iter().zip(&coeff).map(|(v, t)| v[k] * t).sum::<i64>() % P;
                    if x != 0 {
                        assert_eq!(l, 9);
                        surviving += 1;
                    }
                }
                assert!(surviving > 0);
                println!("pure spinor support {surviving}");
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
