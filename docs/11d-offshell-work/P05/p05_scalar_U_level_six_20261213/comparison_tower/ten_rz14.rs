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
fn lc(r: &Row) -> Row {
    let mut out = Row::new();
    for (&(a, b), &x) in r {
        for i in 0..9 {
            let (u, d) = op(a, i);
            let (v, e) = op(b, if i == 8 { 8 } else { i ^ 4 });
            *out.entry((u, v)).or_default() += x * d * e * if i == 8 { 1 } else { 2 }
        }
    }
    out.retain(|_, x| *x != 0);
    out
}
fn proj(a: u32, b: u32, i: usize) -> Row {
    let mut y = Row::from([((a, b), 1)]);
    for (h, w) in [9, -7, 5, -3, 1].into_iter().enumerate() {
        if i == h {
            continue;
        }
        let mut z = lc(&y);
        for (&k, &x) in &y {
            *z.entry(k).or_default() -= w * x
        }
        z.retain(|_, x| *x != 0);
        y = z
    }
    y
}
type T = (u32, u32, u32);
type U = M<T, i64>;
fn shift(u: &U, k: i64) -> U {
    let mut res = U::new();
    for (&(a, b, c), &x) in u {
        for ((i, j), d) in lc(&Row::from([((b, c), x)])) {
            *res.entry((a, i, j)).or_default() += d;
        }
        *res.entry((a, b, c)).or_default() -= k * x;
    }
    res.retain(|_, x| *x != 0);
    res
}
fn raise(u: &U, j: u32) -> U {
    let mut res = U::new();
    for (&(a, b, c), &x) in u {
        for p in 0..3 {
            let mut v = [a, b, c];
            let (s, d) = op(v[p], if j == 3 { 8 } else { j + 5 });
            let (t, e) = op(s, j);
            v[p] = t;
            *res.entry((v[0], v[1], v[2])).or_default() += x * d * e;
        }
    }
    res.retain(|_, x| *x != 0);
    res
}

fn main() {
    let mut paths = vec![];
    for l in include_str!("ten_flip77_z.log").lines().take(4) {
        let z = l
            .split_once('{')
            .unwrap()
            .1
            .split(|x: char| !x.is_ascii_digit() && x != '-')
            .filter_map(|x| x.parse::<i64>().ok())
            .collect::<Vec<_>>();
        let u = z
            .chunks_exact(4)
            .map(|v| ((v[0] as u32, v[1] as u32, v[2] as u32), v[3]))
            .collect::<U>();
        assert!(u
            .keys()
            .all(|&(a, b, c)| plus(plus(wt(a), wt(b)), wt(c)) == [3, 1, 1, 1]));
        assert!(
            (0..4).all(|j| raise(&u, j).is_empty())
                && shift(&u, [-7, 5, -3, 1][paths.len()]).is_empty()
        );
        paths.push(u)
    }

    for a in 0..16 {
        for b in 0..16 {
            assert!(proj(a, b, 6).is_empty());
        }
    }
    for k in [12] {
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
            let raises = rows;
            let mut all = vec![];
            for dir in [0, 1] {
                for h in 0..5 {
                    let mut rows = M::<_, M<usize, i64>>::new();
                    for (i, &(m, f)) in b.iter().enumerate() {
                        for a in 0..16 {
                            if m >> a & 1 != dir {
                                continue;
                            }
                            let (u, d) = if dir == 0 {
                                let (u, e) = op(15 - a, 0);
                                (u, e * sg(a & 10))
                            } else {
                                (a, 1)
                            };
                            if d == 0 {
                                continue;
                            }
                            for (ix, c) in proj(u, f, h) {
                                *rows
                                    .entry((m ^ (1 << a), ix))
                                    .or_default()
                                    .entry(i)
                                    .or_default() += c * d * sgn(m, a);
                            }
                        }
                    }
                    all.push(rows.into_values().collect::<Vec<_>>());
                }
            }
            for subset in [vec![6]] {
                let mut p = M::new();
                let mut visits = 0;
                for r in raises.values().chain(subset.iter().flat_map(|&j| &all[j])) {
                    push(&mut p, &mut visits, r.clone());
                }
                let mut miss = vec![];
                for l in 0..b.len() {
                    if p.contains_key(&l) {
                        continue;
                    }
                    let mut z = vec![0; b.len()];
                    z[l] = 1;
                    for (&i, row) in p.iter().rev() {
                        z[i] = -row.iter().map(|(&j, &x)| x * z[j]).sum::<i64>() % P;
                    }
                    let y = (1..500)
                        .map(|d| {
                            z.iter()
                                .map(|x| (x * d + P / 2).rem_euclid(P) - P / 2)
                                .collect::<Vec<_>>()
                        })
                        .min_by_key(|w| w.iter().map(|x| x.abs()).sum::<i64>())
                        .unwrap();
                    let zero =
                        |r: &M<usize, i64>| r.iter().map(|(&i, &x)| y[i] * x).sum::<i64>() == 0;
                    assert!(raises.values().all(zero));
                    assert_ne!(y[l], 0);
                    let killed: Vec<_> = (0..10).filter(|&j| all[j].iter().all(zero)).collect();
                    assert!(subset.iter().all(|i| killed.contains(i)));
                    if subset == [9] {
                        assert!(killed.contains(&5));
                        println!(
                            "D4 witness {:?}",
                            y.iter()
                                .enumerate()
                                .filter(|p| *p.1 != 0)
                                .collect::<Vec<_>>()
                        );
                    }
                    let mut out = M::<u32, [i64; 4]>::new();
                    for (&(m, f), &x) in b.iter().zip(&y) {
                        if x == 0 {
                            continue;
                        }
                        for (j, path) in paths.iter().enumerate() {
                            for (&(a, b, c), &z) in path {
                                if f != c || a == b || m >> a & 1 == 0 || m >> b & 1 == 0 {
                                    continue;
                                }
                                out.entry(m ^ (1 << a) ^ (1 << b)).or_default()[j] +=
                                    x * z * sgn(m, a) * sgn(m ^ (1 << a), b);
                            }
                        }
                    }
                    out.retain(|_, y| *y != [0; 4]);
                    println!(
                        "head {v:?} Z terms {} first {:?}",
                        out.len(),
                        out.iter()
                            .map(|(m, row)| (*m, row[2]))
                            .filter(|v| v.1 != 0)
                            .collect::<Vec<_>>()
                    );
                    miss.push(killed);
                }
                println!(
                    "{v:?} {subset:?} rank {}/{} exact {miss:?}",
                    p.len(),
                    b.len()
                );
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
