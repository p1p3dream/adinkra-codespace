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
fn highest() -> M<u32, i64> {
    let mut b = (0..65536u32)
        .filter(|m| m.count_ones() == 13 && weight(*m, wt) == [3, 1, 1, 1])
        .map(|m| (m, 0u32))
        .collect::<Vec<_>>();
    let mut n = 0;
    b.reverse();
    let off = 0;
    n += b.len();
    let mut rows = M::<(u32, u32, u32), M<usize, i64>>::new();
    for (i, &(m, f)) in b.iter().enumerate() {
        for j in 0..4 {
            for a in 0..16 {
                if m >> a & 1 == 0 {
                    continue;
                }
                let (c, d) = op(a, if j == 3 { 8 } else { j + 5 });
                let (z, e) = op(c, j);
                if d * e == 0 || m >> z & 1 == 1 {
                    continue;
                }
                let h = m ^ (1 << a);
                *rows
                    .entry((j, h | (1 << z), f))
                    .or_default()
                    .entry(i + off)
                    .or_default() += sgn(m, a) * sgn(h, z) * d * e;
            }
            for (a, z, d) in if j == 3 {
                [(8, 3, 2), (7, 8, -1)]
            } else {
                [(j + 1, j, 1), (j + 4, j + 5, -1)]
            } {
                if f >> a & 1 == 0 || f >> z & 1 == 1 {
                    continue;
                }
                let h = f ^ (1 << a);
                *rows
                    .entry((j, m, h | (1 << z)))
                    .or_default()
                    .entry(i + off)
                    .or_default() += sgn(f, a) * sgn(h, z) * d;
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
    let mut basis = vec![];
    for j in 0..b.len() {
        if piv.contains_key(&j) {
            continue;
        }
        let mut z = vec![0; b.len()];
        z[j] = 1;
        for (&i, y) in piv.iter().rev() {
            z[i] = -y.iter().map(|(&p, &t)| t * z[p]).sum::<i64>() % P
        }
        basis.push(z);
    }

    assert_eq!(basis.len(), 1);
    let mut f = M::new();
    for (&(m, _), &c) in b.iter().zip(&basis[0]) {
        if c == 0 {
            continue;
        }
        for k in 0..65536u32 {
            if k.count_ones() != 4 || k & m != k || weight(k, wt) != [2; 4] {
                continue;
            }
            let mut v = 0;
            for p in 1..16u32 {
                if p.count_ones() != 2 {
                    continue;
                }
                for i in 0..16 {
                    if k >> i & 1 == 0 {
                        continue;
                    }
                    for j in i + 1..16 {
                        if k >> j & 1 == 0 {
                            continue;
                        }
                        let l = 1 << i | 1 << j;
                        let r = k ^ l;
                        v += sh(l, r)
                            * sh(p, 15 ^ p)
                            * pair(i, j, p)
                            * pair(r.trailing_zeros(), 31 - r.leading_zeros(), 15 ^ p);
                    }
                }
            }
            *f.entry(m ^ k).or_default() += c * sh(k, m ^ k) * v;
        }
    }
    f.retain(|_, x| *x % P != 0);
    println!("four highest {:?}", f);
    assert!(!f.is_empty());
    f
}
fn sh(a: u32, b: u32) -> i64 {
    (0..16)
        .filter(|i| a >> i & 1 != 0)
        .map(|i| sgn(b, i))
        .product()
}
fn pair(mut i: u32, j: u32, p: u32) -> i64 {
    let mut z = sg(j & 10);
    for t in 0..4 {
        if p >> t & 1 != 0 {
            let (a, b) = op(i, t + 4);
            i = a;
            z *= b;
        }
    }
    if i + j == 15 {
        z
    } else {
        0
    }
}
fn main() {
    for a in 0..16 {
        for b in 0..16 {
            assert!(proj(a, b, 6).is_empty());
        }
    }
    for k in [10] {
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
            let mut q = M::new();
            let mut visits = 0;
            for r in raises.values() {
                push(&mut q, &mut visits, r.clone())
            }
            println!("head {v:?} highest null {}", b.len() - q.len());
            let mut obs = M::<u32, M<usize, i64>>::new();
            for (i, &(m, f)) in b.iter().enumerate() {
                if f == 15 && m >> 15 == 1 {
                    obs.entry(m ^ 32768).or_default().insert(i, sgn(m, 15));
                }
            }
            let mut checkrows = raises.clone();
            if v[1] == 1 {
                for (m, c) in highest() {
                    obs.entry(m).or_default().insert(b.len(), c % P);
                }
            }
            for r in obs.values() {
                push(&mut q, &mut visits, r.clone())
            }
            println!("has free pure? {}", !q.contains_key(&b.len()));
            let mut y = vec![0; b.len() + 1];
            let free = (0..b.len() + usize::from(v[1] == 1))
                .filter(|j| !q.contains_key(j))
                .collect::<Vec<_>>();
            assert_eq!(free.len(), 1);
            y[free[0]] = 1;
            for (&i, r) in q.iter().rev() {
                y[i] = -r.iter().map(|(&j, &a)| y[j] * a).sum::<i64>() % P;
            }
            assert_eq!(y[b.len()], 0);
            let mut found = false;
            for d in 1..=1000 {
                let z: Vec<_> = y
                    .iter()
                    .map(|x| (x * d + P / 2).rem_euclid(P) - P / 2)
                    .collect();
                if z.iter().any(|x| x.abs() > 128) {
                    continue;
                }
                if checkrows
                    .values()
                    .any(|r| r.iter().map(|(&i, &v)| v * z[i]).sum::<i64>() != 0)
                {
                    continue;
                }
                y = z;
                found = true;
                println!(
                    "exact d {d} nonzero {} max {}",
                    y.iter().filter(|x| **x != 0).count(),
                    y.iter().map(|x| x.abs()).max().unwrap()
                );
                break;
            }
            assert!(found);
            for h in 0..5 {
                let mut check = M::new();
                for (&(m, f), &x) in b.iter().zip(&y) {
                    if x == 0 {
                        continue;
                    }
                    for j in 0..16 {
                        if m >> j & 1 != 0 {
                            for (key, c) in proj(j, f, h) {
                                *check.entry((m ^ (1 << j), key)).or_insert(0i64) +=
                                    x * c * sgn(m, j);
                            }
                        }
                    }
                }
                if [0, 1, 4].contains(&h) {
                    assert!(check.values().all(|&x| x == 0))
                }
                println!(
                    "D{h} nonzero {}",
                    check.values().filter(|x| **x % P != 0).count()
                );
            }
            println!(
                "{v:?} with 15,15 rank {} of {} visits {visits}",
                q.len(),
                b.len() + usize::from(v[1] == 1)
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
