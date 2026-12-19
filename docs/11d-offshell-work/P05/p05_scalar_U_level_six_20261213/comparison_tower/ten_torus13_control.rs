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
        b.reverse();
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

        let mut seed = M::<W, Vec<Sparse>>::new();
        let mut raw = M::<u32, Sparse>::new();
        for (i, &(m, f, l)) in b.iter().enumerate() {
            for s in (1u32..16).step_by(2) {
                let (r, d) = op(15 - s, 0);
                assert_ne!(d, 0);
                if m >> r & 1 != 0 {
                    continue;
                }
                let sign = d * sg(r & 10) * sgn(m, r);
                for (t, y) in base.iter().enumerate() {
                    if y[i] != 0 {
                        let key = pack(t, s, f, l);
                        raw.entry(m | (1 << r))
                            .or_default()
                            .insert(key, sign * y[i]);
                    }
                }
            }
        }
        for col in raw.into_values() {
            let mut w = None;
            for &id in col.keys() {
                let (_, s, f, l) = unpack(id);
                let y = plus(plus(wt(s), wt(f)), axis(l));
                assert!(w.is_none() || w == Some(y));
                w = Some(y);
            }
            seed.entry(w.unwrap()).or_default().push(col);
        }
        let types: Vec<_> = base
            .iter()
            .map(|y| {
                let pure = b[y.iter().position(|&a| a != 0).unwrap()].2 == 9;
                assert!(b.iter().zip(y).all(|(k, x)| *x == 0 || (k.2 == 9) == pure));
                pure
            })
            .collect();

        for w in [[5, 3, 1, 1], [3, 3, 3, 1], [5, 1, 1, 1]] {
            let mut spaces = M::<W, M<usize, Sparse>>::new();
            let mut count = 0;
            let mut inc = M::new();
            for (t, &is_s) in types.iter().enumerate() {
                for l in 0..10 {
                    if l == 8 || (l == 9) != is_s {
                        continue;
                    }
                    for f in 0..16 {
                        for s in 0..16 {
                            for c in 0..s {
                                if plus(plus(wt(c), wt(s)), plus(wt(f), axis(l))) == w {
                                    inc.insert((c, pack(t, s, f, l)), (count, 1i64));
                                    inc.insert((s, pack(t, c, f, l)), (count, -1));
                                    count += 1;
                                }
                            }
                        }
                    }
                }
            }
            let mut rank = M::new();
            let mut seen = 0;

            let mut layer = M::<W, Vec<Sparse>>::new();
            let dist = |y: W| {
                y.iter()
                    .zip(w)
                    .map(|(&a, b)| ((a - b).abs() - 1).abs())
                    .sum::<i32>()
            };
            for (u, group) in &seed {
                for bits in (0..16).rev() {
                    let tr: W =
                        std::array::from_fn(|i| u[i] * if bits >> i & 1 == 0 { 1 } else { -1 });
                    if dist(tr) > 4 {
                        continue;
                    }
                    for col in group {
                        let mut z = Sparse::new();
                        for (&id, &val) in col {
                            let (t, mut s, mut f, mut l) = unpack(id);
                            let mut d = val;
                            for i in 0..4 {
                                if bits >> i & 1 != 0 {
                                    d *= sgn(s, i) * sgn(f, i);
                                    s ^= 1 << i;
                                    f ^= 1 << i;
                                    if l == i || l == i + 4 {
                                        l ^= 4
                                    } else if l != 9 {
                                        d *= -1
                                    }
                                }
                            }

                            z.insert(pack(t, s, f, l), d);
                        }
                        layer.entry(tr).or_default().push(z);
                    }
                }
            }
            for left in [2, 1, 0] {
                let mut next = M::<W, Vec<Sparse>>::new();
                for (y, mut group) in layer {
                    let mut visited = 0;
                    let mut piv = M::new();
                    group.sort_by_key(|x| x.len());
                    for col in group {
                        if !insert(&mut piv, col.clone(), &mut visited) {
                            continue;
                        }
                        if dist(y) == 0 {
                            let small = col
                                .iter()
                                .filter(|(k, _)| *k % 10 != 8)
                                .map(|(&i, &x)| (i, x))
                                .collect();
                            insert(spaces.entry(y).or_default(), small, &mut visited);
                        }
                        if left == 0 {
                            continue;
                        }
                        for i in (0..8).rev() {
                            let target = plus(y, axis(i));
                            if dist(target) > 2 * (left - 1) {
                                continue;
                            }
                            let mut z = Sparse::new();
                            for (&id, &d) in &col {
                                let (t, s, f, l) = unpack(id);
                                let mut add = |s, f, l, q| {
                                    if q != 0 {
                                        *z.entry(pack(t, s, f, l)).or_default() += d * q;
                                    }
                                };
                                let (a, e) = op(s, i);
                                add(a, f, l, e * sg(s));
                                let (a, e) = op(f, i);
                                add(s, a, l, e * sg(f));
                                if l == 8 {
                                    add(s, f, i, 2)
                                }
                                if l == i ^ 4 {
                                    add(s, f, 8, -1)
                                }
                            }
                            z.retain(|_, x| {
                                *x %= P;
                                *x != 0
                            });
                            if !z.is_empty() {
                                next.entry(target).or_default().push(z);
                            }
                        }
                    }
                }
                layer = next;
                println!(
                    "level {left} ranks {}",
                    spaces.values().map(|r| r.len()).sum::<usize>()
                );
            }
            for c in 0..16 {
                let y = plus(w, wt(15 - c));
                if !spaces.contains_key(&y) {
                    continue;
                }
                for row in spaces[&y].values() {
                    let mut col = Sparse::new();
                    for (&key, &x) in row {
                        if let Some(&(i, d)) = inc.get(&(c, key)) {
                            col.insert(i, x * d);
                        }
                    }
                    insert(&mut rank, col, &mut seen);
                }
            }
            println!(
                "weight {w:?} cols {count} rank {} free {} visits {seen}",
                rank.len(),
                count - rank.len()
            );
            assert_eq!(rank.len(), count);
        }
    }
}
fn pack(t: usize, s: u32, f: u32, l: u32) -> usize {
    ((t * 16 + s as usize) * 16 + f as usize) * 10 + l as usize
}
fn unpack(id: usize) -> (usize, u32, u32, u32) {
    (
        id / 2560,
        (id / 160 % 16) as u32,
        (id / 10 % 16) as u32,
        (id % 10) as u32,
    )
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
type Sparse = M<usize, i64>;
fn insert(piv: &mut M<usize, Sparse>, mut col: Sparse, v: &mut usize) -> bool {
    col.retain(|_, x| *x != 0);
    while let Some((&i, &x)) = col.first_key_value() {
        if let Some(y) = piv.get(&i) {
            *v += y.len();
            assert!(*v < 200000000);
            for (&j, &t) in y {
                let u = col.entry(j).or_default();
                *u = (*u - x * t) % P;
                if *u == 0 {
                    col.remove(&j);
                }
            }
        } else {
            let a = inv(x);
            for t in col.values_mut() {
                *t = *t * a % P;
            }
            piv.insert(i, col);
            return true;
        }
    }
    false
}
