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
            let mut one = M::<(u32, u32), M<usize, i64>>::new();
            for (i, &(m, f)) in b.iter().enumerate() {
                for a in 0..16 {
                    if m >> a & 1 == 1 {
                        for j in 0..9 {
                            let (u, t) = op(a, j);
                            if u + f == 15 && t != 0 {
                                one.entry((m ^ (1 << a), j))
                                    .or_default()
                                    .insert(i, t * sg(f & 10) * sgn(m, a));
                            }
                        }
                    }
                }
            }
            for r in one.values() {
                push(&mut q, &mut visits, r.clone());
            }
            println!("D1 remaining {}", b.len() - q.len());
            let mut four = M::<u32, M<usize, i64>>::new();
            for (i, &(m, f)) in b.iter().enumerate() {
                if f == 15 && m >> 15 == 1 {
                    four.entry(m ^ 32768).or_default().insert(i, sgn(m, 15));
                }
            }
            if v == [3; 4] {
                let c = pure4();
                assert!(!c.is_empty());
                for (m, w) in c {
                    four.entry(m).or_default().insert(b.len(), w);
                }
            }
            for r in four.values() {
                push(&mut q, &mut visits, r.clone());
            }
            println!(
                "joint remaining {} pure pivot {}",
                b.len() + usize::from(v == [3; 4]) - q.len(),
                q.contains_key(&b.len())
            );
        }
    }
}
fn blade(a: u32, b: u32, i: u32, j: u32) -> i64 {
    let (p, x) = op(a, j);
    let (q, y) = op(p, i);
    let (r, u) = op(a, i);
    let (t, v) = op(r, j);
    sg(b & 10) * (x * y * i64::from(q + b == 15) - u * v * i64::from(t + b == 15))
}
fn dual(i: u32) -> u32 {
    if i == 8 {
        8
    } else {
        i ^ 4
    }
}
fn mu(i: u32) -> i64 {
    if i == 8 {
        1
    } else {
        2
    }
}

fn form(a: u32, b: u32, axes: &[u32]) -> i64 {
    if axes.len() == 2 {
        return blade(a, b, axes[0], axes[1]);
    }
    if axes.len() == 3 {
        let mut t = 0;
        for i in 0..3 {
            let (p, d) = op(a, axes[i]);
            t += d * blade(p, b, axes[(i + 1) % 3], axes[(i + 2) % 3]);
        }
        return t;
    }
    assert_eq!(axes.len(), 0);
    sg(b & 10) * i64::from(a + b == 15)
}
fn probe(a: u32, b: u32, f: u32, u: u32) -> [i64; 4] {
    let mut r = [0; 4];
    for n in [4u32, 5] {
        for m in 0u32..1 << n {
            if m.count_ones() != 2 {
                continue;
            }
            let mut is = vec![];
            let mut js = vec![];
            let mut sign = 1;
            for i in 0..n {
                if m >> i & 1 == 1 {
                    is.push(4 + i);
                    if js.len() % 2 == 1 {
                        sign = -sign
                    }
                } else {
                    js.push(4 + i)
                }
            }
            if n == 5 {
                r[1] += sign * form(a, b, &is) * form(f, u, &js);
                r[2] += sign * form(a, b, &js) * form(f, u, &is);
            } else {
                r[0] += sign * form(a, b, &is) * form(f, u, &js);
                for h in 0..9 {
                    r[3] += sign
                        * mu(h)
                        * form(a, b, &[is[0], is[1], h])
                        * form(f, u, &[js[0], js[1], dual(h)]);
                }
            }
        }
    }
    r
}
fn pure4() -> M<u32, i64> {
    let mut cols = vec![];
    for m in 0u32..65536 {
        if m.count_ones() != 12 {
            continue;
        }
        for f in 0..16 {
            if plus(weight(m, wt), wt(f)) == [3; 4] {
                cols.push((m, f));
            }
        }
    }
    assert_eq!(cols.len(), 11);
    let mut occ = M::<_, M<usize, i64>>::new();

    for (k, &(m, f)) in cols.iter().enumerate() {
        for a in 0..16 {
            if m >> a & 1 == 0 {
                continue;
            }
            for i in 0..9 {
                let (x, h) = op(a, i);
                if x + f == 15 && h != 0 {
                    occ.entry((m ^ (1 << a), i))
                        .or_default()
                        .insert(k, h * sg(f & 10) * sgn(m, a));
                }
            }
        }
    }
    let mut piv = M::new();
    let mut visits = 0;
    for r in occ.values() {
        push(&mut piv, &mut visits, r.clone())
    }
    assert_eq!(piv.len(), 10);
    let mut y = vec![0; 11];
    y[(0..11).find(|k| !piv.contains_key(k)).unwrap()] = 1;
    for (&i, r) in piv.iter().rev() {
        let x = -r.iter().map(|(&j, &v)| y[j] * v).sum::<i64>();
        y[i] = (x + P / 2).rem_euclid(P) - P / 2;
    }
    for r in occ.values() {
        assert_eq!(r.iter().map(|(&j, &v)| y[j] * v).sum::<i64>(), 0);
    }
    println!("head {cols:?} {y:?}");
    let mut mixed = M::<_, [i64; 4]>::new();
    let mut pure = M::<u32, [i64; 4]>::new();
    for (&(m, f), &coef) in cols.iter().zip(&y) {
        for a in 0..16 {
            if m >> a & 1 == 0 {
                continue;
            }
            let n = m ^ (1 << a);
            for b in 0..a {
                if n >> b & 1 == 0 {
                    continue;
                }
                let r = n ^ (1 << b);
                let w = coef * sgn(m, a) * sgn(n, b);
                for u in 0..16 {
                    let p = probe(a, b, f, u);
                    let row = mixed.entry((r, u)).or_default();
                    for j in 0..4 {
                        row[j] += w * p[j]
                    }
                    if r >> u & 1 != 0 {
                        for i in 0..4 {
                            pure.entry(r ^ (1 << u)).or_default()[i] += w * sgn(r, u) * p[i];
                        }
                    }
                }
            }
        }
    }
    return pure
        .into_iter()
        .filter(|(_, w)| w[0] != 0)
        .map(|(m, w)| (m, w[0]))
        .collect();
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
