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
    for v in [[3, 1, 1, 1]] {
        let mut b = vec![];
        for m in 0u32..65536 {
            if m.count_ones() != 10 {
                continue;
            }
            for f in 0..16 {
                for l in 9..10 {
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
                    *rows
                        .entry((9, m | (1 << z), mask, 0))
                        .or_default()
                        .entry(i)
                        .or_default() += c * d * sgn(m, z);
                }
            }
        }
        let mut piv = M::new();
        let mut visits = 0;
        for row in rows.values() {
            push(&mut piv, &mut visits, row.clone());
        }
        assert_eq!(piv.len() + 1, b.len());
        let j = (0..b.len()).find(|i| !piv.contains_key(i)).unwrap();
        let mut y = vec![0; b.len()];
        y[j] = 1;
        for (&i, row) in piv.iter().rev() {
            y[i] = -row.iter().map(|(&a, &x)| x * y[a]).sum::<i64>() % P;
        }
        let mut found = false;
        for d in 1..=1000 {
            let z: Vec<_> = y
                .iter()
                .map(|x| (x * d + P / 2).rem_euclid(P) - P / 2)
                .collect();
            if rows
                .values()
                .all(|row| row.iter().map(|(&a, &x)| x * z[a]).sum::<i64>() == 0)
            {
                println!(
                    "cols {} equations {} rank {} verified max {} free {} {:?} {} nz {}",
                    b.len(),
                    rows.len(),
                    piv.len(),
                    z.iter().map(|x| x.abs()).max().unwrap(),
                    j,
                    b[j],
                    d,
                    z.iter().filter(|x| **x != 0).count()
                );
                assert!(z[j] != 0);
                found = true;
                break;
            }
        }
        assert!(found);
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
