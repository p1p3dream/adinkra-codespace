use std::collections::BTreeMap as M;
type W = [i32; 4];
const P: i64 = 998244353;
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

fn trial(k: u32, t: W, h: u32, forbidden: u32) {
    let mut b = vec![];
    for m in 0u32..65536 {
        if m.count_ones() != k || m & forbidden != 0 {
            continue;
        }
        for f in 0u32..512 {
            if !(1..=h).contains(&f.count_ones()) {
                continue;
            }
            let w = plus(weight(m, wt), weight(f, axis));
            for s in 0..16 {
                if plus(w, wt(s)) == t {
                    b.push((m, s, f));
                }
            }
        }
    }
    b.reverse();
    let mut rows = M::<(u32, u32, u32, u32), M<usize, i64>>::new();
    for (i, &(m, s, f)) in b.iter().enumerate() {
        for j in 0..4 {
            for a in 0..=16 {
                let x = if a == 16 {
                    s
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
                let (key, v) = if a == 16 {
                    ((j, m, z, f), 1)
                } else {
                    if m >> z & 1 != 0 {
                        continue;
                    }
                    let r = m ^ (1 << a);
                    ((j, r | (1 << z), s, f), sgn(m, a) * sgn(r, z))
                };
                *rows.entry(key).or_default().entry(i).or_default() += v * d * e;
            }
            for (a, z, d) in if j == 3 {
                [(8, 3, 2), (7, 8, -1)]
            } else {
                [(j + 1, j, 1), (j + 4, j + 5, -1)]
            } {
                if f >> a & 1 == 0 || f >> z & 1 != 0 {
                    continue;
                }
                let g = f ^ (1 << a);
                *rows
                    .entry((j, m, s, g | (1 << z)))
                    .or_default()
                    .entry(i)
                    .or_default() += sgn(f, a) * sgn(g, z) * d;
            }
        }
        for j in 0..9 {
            if f >> j & 1 != 0 {
                let (a, d) = op(s, j);
                *rows
                    .entry((4, m, a, f ^ (1 << j)))
                    .or_default()
                    .entry(i)
                    .or_default() += sgn(f, j) * d;
            }
        }
    }
    let mut queues = vec![Vec::new(); b.len()];
    let mut visits = 0usize;
    for mut row in rows.into_values() {
        row.retain(|_, x| *x != 0);
        if let Some((&i, _)) = row.first_key_value() {
            queues[i].push(row);
        }
    }
    let mut piv = M::new();
    for i in 0..b.len() {
        let mut r = std::mem::take(&mut queues[i]);
        if r.is_empty() {
            continue;
        }
        let pos = (0..r.len()).min_by_key(|&j| r[j].len()).unwrap();
        let mut y = r.swap_remove(pos);
        assert!(y[&i] % P != 0);
        let a = inv(y[&i]);
        for t in y.values_mut() {
            *t = *t * a % P;
        }
        for mut z in r {
            let c = z[&i];
            visits += y.len();
            assert!(visits < 200000000);
            for (&j, &x) in &y {
                let v = z.entry(j).or_default();
                *v = (*v - c * x) % P;
                if *v == 0 {
                    z.remove(&j);
                }
            }
            if let Some((&j, _)) = z.first_key_value() {
                assert!(j > i);
                queues[j].push(z);
            }
        }
        piv.insert(i, y);
    }

    let free = (0..b.len())
        .filter(|i| !piv.contains_key(i))
        .collect::<Vec<_>>();
    let mut basis = vec![];
    for &j in &free {
        let mut v = vec![0; b.len()];
        v[j] = 1;
        for (&i, row) in piv.iter().rev() {
            for (&l, &x) in row {
                if i != l {
                    v[i] = (v[i] - v[l] * x) % P
                }
            }
        }
        basis.push(v);
    }
    println!(
        "head {t:?} columns {} free {} visits {visits}",
        b.len(),
        free.len()
    );

    let cut = basis
        .iter()
        .map(|y| {
            let isw = b[y.iter().position(|&x| x != 0).unwrap()].2.count_ones() == 2;
            assert!(b
                .iter()
                .zip(y)
                .all(|(k, x)| *x == 0 || (k.2.count_ones() == 2) == isw));
            isw
        })
        .collect::<Vec<_>>();
    let mut order = (0..basis.len()).collect::<Vec<_>>();
    order.sort_by_key(|&i| cut[i]);
    let start = cut.iter().filter(|&&x| !x).count();
    let basis = order.iter().map(|&i| basis[i].clone()).collect::<Vec<_>>();
    println!("Z={start} W={}", free.len() - start);

    for grade in 1..=3 {
        for ax in 0..1 {
            let mut rows = M::<(u32, u32, u32), Vec<i64>>::new();
            for (i, &(m, s, f)) in b.iter().enumerate() {
                if f >> ax & 1 == 0 || s >> (ax % 4) & 1 == ax / 4 || f >> (ax ^ 4) & 1 == 1 {
                    continue;
                }
                if basis.iter().all(|v| v[i] == 0) {
                    continue;
                }
                let rem = f ^ (1 << ax);
                for r in 0..16u32 {
                    let occupied = m >> r & 1 == 1;
                    if !occupied && r & 1 == 0 {
                        continue;
                    }
                    for slot in 0..if occupied { 1 } else { 9 } {
                        let (a, c) = if occupied { (r, 1) } else { op(16 - r, slot) };
                        if c == 0 {
                            continue;
                        }
                        let (a, e) = op(a, ax ^ 4);
                        if e == 0 {
                            continue;
                        }

                        for j in 0u32..256 {
                            if j.count_ones() != grade
                                || j & (j >> 4) != 0
                                || j & (1 << ax | 1 << (ax ^ 4)) != 0
                                || j & rem != rem
                            {
                                continue;
                            }
                            let mut y = a;
                            let mut u = sgn(f, ax);
                            for l in 0..8 {
                                if (j ^ rem) >> l & 1 != 0 {
                                    let (z, d) = op(y, l ^ 4);
                                    y = z;
                                    u *= d * sg(rem >> (l + 1));
                                }
                            }
                            if u == 0 || y + s != 15 {
                                continue;
                            }
                            let sign = sg(s & 10)
                                * u
                                * e
                                * c
                                * sgn(m, r)
                                * if occupied { 1 } else { sg(r & 10) };
                            let row = rows
                                .entry((if occupied { 9 } else { slot }, m ^ 1 << r, j))
                                .or_insert_with(|| vec![0; basis.len()]);
                            for (h, v) in basis.iter().enumerate() {
                                row[h] = (row[h] + sign * v[i]) % P
                            }
                        }
                    }
                }
            }
            let mut p = M::new();
            let mut o = M::new();
            for ((slot, _, _), r) in rows {
                if slot == 9 {
                    reduce(&mut o, &[r.clone()])
                }
                reduce(&mut p, &[r])
            }
            println!(
                "grade {grade} axis {ax} occupied {} joint {}/{}",
                o.len(),
                p.len(),
                basis.len()
            )
        }
    }
}
fn reduce(piv: &mut M<usize, Vec<i64>>, rows: &[Vec<i64>]) {
    for v in rows {
        let mut r = v.clone();
        for j in 0..r.len() {
            let c = r[j];
            if c == 0 {
                continue;
            }
            if let Some(z) = piv.get(&j) {
                for k in j..r.len() {
                    r[k] = (r[k] - c * z[k]) % P
                }
            } else {
                let s = inv(c);
                for x in &mut r {
                    *x = *x * s % P
                }
                piv.insert(j, r);
                break;
            }
        }
    }
}
fn main() {
    for t in [[3, 3, 3, 3], [3, 1, 1, 1]] {
        trial(10, t, 2, 0)
    }
}
