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
        for row in rows.into_values() {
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

        let mut p = M::new();
        for h in [2, 1] {
            for dir in [0] {
                let mut r = M::<(u32, u32, u32), Vec<i64>>::new();
                for (i, &(m, f, l)) in b.iter().enumerate() {
                    if l == 9 {
                        continue;
                    }
                    if l == 8 {
                        continue;
                    }
                    let p = l ^ 4;
                    for mask in (0u32..512)
                        .filter(|&x| x.count_ones() == h && x >> p & 1 == 1 && x >> l & 1 == 0)
                    {
                        let (w, mut c) = (mask, 1);
                        let mut a = f;
                        for j in (0..9).rev() {
                            if w >> j & 1 == 0 {
                                continue;
                            }
                            if j < 8 && w >> (j ^ 4) & 1 != 0 {
                                if j < 4 {
                                    c *= if a >> j & 1 == 1 { 1 } else { -1 }
                                }
                                continue;
                            }
                            let (x, d) = op(a, j);
                            a = x;
                            c *= d;
                        }
                        let (z, d) = if dir == 0 {
                            op(a, 0)
                        } else {
                            (15 - a, sg(a & 10))
                        };
                        if c * d == 0 || m >> z & 1 != dir {
                            continue;
                        }
                        let row = r
                            .entry((m ^ (1 << z), mask, p))
                            .or_insert_with(|| vec![0; base.len()]);
                        for (j, vec) in base.iter().enumerate() {
                            row[j] += vec[i] * c * d * sgn(m, z)
                        }
                    }
                }

                for row in r.values() {
                    push(
                        &mut p,
                        &mut visits,
                        row.iter().copied().enumerate().collect(),
                    );
                    if p.len() == base.len() {
                        break;
                    }
                }
                println!(
                    "H{h} dir{dir} rows {} null {} visits {visits}",
                    r.len(),
                    base.len() - p.len()
                );
            }
        }
        for h in [4] {
            let mut r = M::<(u32, u32), Vec<i64>>::new();
            for (i, &(m, f, l)) in b.iter().enumerate() {
                for mask in (0u32..512).filter(|&x| x.count_ones() == h && (x & (x >> 4) & 15) == 0)
                {
                    let (w, mut c) = if l == 9 {
                        (mask, 1)
                    } else {
                        let p = if l == 8 { 8 } else { l ^ 4 };
                        if mask >> p & 1 == 0 {
                            continue;
                        }
                        (mask ^ (1 << p), sgn(mask, p) * if l == 8 { 2 } else { 1 })
                    };
                    let mut a = f;
                    for j in (0..9).rev() {
                        if w >> j & 1 == 0 {
                            continue;
                        }
                        if j < 8 && w >> (j ^ 4) & 1 != 0 {
                            if j < 4 {
                                c *= if a >> j & 1 == 1 { 1 } else { -1 }
                            }
                            continue;
                        }
                        let (x, d) = op(a, j);
                        a = x;
                        c *= d;
                    }
                    let (z, d) = op(a, 0);
                    if c * d == 0 || m >> z & 1 != 0 {
                        continue;
                    }
                    let row = r
                        .entry((m | (1 << z), mask))
                        .or_insert_with(|| vec![0; base.len()]);
                    for (j, vec) in base.iter().enumerate() {
                        row[j] += vec[i] * c * d * sgn(m, z)
                    }
                }
            }
            let mut p = p.clone();
            for row in r.values() {
                push(
                    &mut p,
                    &mut visits,
                    row.iter().copied().enumerate().collect(),
                );
                if p.len() == base.len() {
                    break;
                }
            }
            println!(
                "G{h} rows {} null {} visits {visits}",
                r.len(),
                base.len() - p.len()
            );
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
