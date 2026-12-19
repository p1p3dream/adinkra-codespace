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
    for (&(s, f), &x) in r {
        for i in 0..9 {
            if f >> i & 1 == 0 {
                continue;
            }
            let (a, d) = op(s, i);
            let h = f ^ (1 << i);
            for j in 0..9 {
                if h >> j & 1 != 0 {
                    continue;
                }
                let (b, e) = op(a, if j == 8 { 8 } else { j ^ 4 });
                *out.entry((b, h | (1 << j))).or_default() +=
                    x * d * e * sgn(f, i) * sgn(h, j) * if j == 8 { 1 } else { 2 };
            }
        }
    }
    out.retain(|_, x| *x != 0);
    out
}
fn residual(r: &Row, roots: &[i64]) -> Row {
    let mut z = r.clone();
    for &t in roots {
        let mut d = lc(&z);
        for (&i, &x) in &z {
            *d.entry(i).or_default() -= t * x;
        }
        d.retain(|_, x| *x != 0);
        z = d;
    }
    z
}

fn read(r: &Row, t: usize) -> Row {
    let mut out = Row::new();
    for (&(s, m), &val) in r {
        // Project on the source degree, then remove the excess form axes.
        let k = m.count_ones() as usize;
        let mut u = Row::from([((s, m), val)]);
        let ev = |h: usize| ((k - h) * (10 - k - h)) as i64;
        for j in (0..=k).rev() {
            if j != t {
                let mut w = lc(&u);
                for (&ix, &v) in &u {
                    *w.entry(ix).or_default() -= ev(j) * v;
                }
                w.retain(|_, x| *x != 0);
                u = w;
            }
        }
        for _ in t..m.count_ones() as usize {
            let mut w = Row::new();
            for (&(a, f), &v) in &u {
                for i in 0..9 {
                    if f >> i & 1 == 0 {
                        continue;
                    }
                    let (b, c) = op(a, i);
                    *w.entry((b, f ^ (1 << i))).or_default() += c * v * sgn(f, i);
                }
            }
            u = w;
        }
        for (ix, v) in u {
            *out.entry(ix).or_default() += v;
        }
    }
    out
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
    let f4 = highest();
    for (k, top, name) in [(9, 3, 64u32)] {
        println!("k {k} top {top} V{name}");
        let forms: Vec<_> = (0u32..512)
            .filter(|m| (2..=4).contains(&m.count_ones()))
            .collect();
        let mut n = 0;
        for v in [[3, 1, 1, 1], [3, 3, 3, 3]] {
            let mut b = vec![];
            for m in 0u32..65536 {
                if m.count_ones() != k {
                    continue;
                }
                let w = weight(m, wt);
                for &f in &forms {
                    if plus(w, weight(f, axis)) == v {
                        if f.count_ones() == 4 {
                            b.push((m, f))
                        } else {
                            // Independent lower-species components for each slot.
                            for slot in (0..10).rev() {
                                if name >> slot & 1 != 0 && f.count_ones() >= slot % 5 {
                                    b.push((m, f | ((slot + 1) << 9)));
                                }
                            }
                        }
                    }
                }
            }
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
            println!(
                "v {v:?} cols {} free {} visits {visits}",
                b.len(),
                basis.len()
            );
            let mut piv4 = M::new();
            let mut hit = vec![0; basis.len()];
            for (i, &(m, f)) in b.iter().enumerate() {
                if f == 15 {
                    let mut row = basis.iter().map(|v| v[i]).collect::<Vec<_>>();
                    let mut rhs = if v[1] == 1 {
                        *f4.get(&m).unwrap_or(&0) % P
                    } else {
                        0
                    };
                    for j in 0..row.len() {
                        let c = row[j];
                        if c == 0 {
                            continue;
                        }
                        if let Some((r, t)) = piv4.get(&j) as Option<&(Vec<i64>, i64)> {
                            for k in j..row.len() {
                                row[k] = (row[k] - c * r[k]) % P;
                            }
                            rhs = (rhs - c * t) % P;
                        } else {
                            let d = inv(c);
                            for x in &mut row {
                                *x = *x * d % P;
                            }
                            piv4.insert(j, (row.clone(), rhs * d % P));
                            rhs = 0;
                            break;
                        }
                    }
                    assert_eq!(rhs, 0);
                }
            }
            for (&j, (r, t)) in piv4.iter().rev() {
                hit[j] = (t - r.iter().zip(&hit).map(|(a, b)| a * b).sum::<i64>()) % P;
            }
            let mut nb = vec![];
            for (j, z) in basis.iter().enumerate() {
                if !piv4.contains_key(&j) {
                    assert!(b.iter().zip(z).all(|(&(_, f), &x)| f >= 512 || x % P == 0));
                    nb.push(z.clone())
                }
            }
            if v[1] == 1 {
                nb.push(
                    (0..b.len())
                        .map(|i| basis.iter().zip(&hit).map(|(r, c)| r[i] * c).sum::<i64>() % P)
                        .collect(),
                );
            }
            println!("restricted {}", nb.len());
            let basis = nb;
            let mut pl = M::<usize, Vec<i64>>::new();
            for slot in (0..10).rev() {
                if name >> slot & 1 == 0 {
                    continue;
                }
                for axis_id in 0..1 {
                    if v[axis_id] != 3 {
                        continue;
                    }
                    let mut blocks = M::<u32, M<(u32, u32), M<usize, i64>>>::new();
                    for (i, &(m, f)) in b.iter().enumerate() {
                        if f >> 9 != 0 && f >> 9 != slot + 1 {
                            continue;
                        }
                        let f = f & 511;
                        if f.count_ones() < slot % 5 {
                            continue;
                        }
                        for r in 0..16 {
                            let (h, a, c) = if slot >= 5 {
                                if m >> r & 1 == 0 {
                                    continue;
                                }
                                (m ^ (1 << r), r, sgn(m, r))
                            } else {
                                if r >> axis_id & 1 == 0 || m >> r & 1 != 0 {
                                    continue;
                                }
                                let (a, d) = op(15 - r, axis_id as u32);
                                (m | (1 << r), a, d * sg(r & 10) * sgn(m, r))
                            };
                            *blocks
                                .entry(h)
                                .or_default()
                                .entry((a, f))
                                .or_default()
                                .entry(off + i)
                                .or_default() += c;
                        }
                    }

                    for (h, block) in blocks {
                        if pl.len() == basis.len() {
                            break;
                        }
                        let mut cols = M::<usize, Row>::new();
                        for (ix, row) in block {
                            for (col, x) in row {
                                *cols.entry(col).or_default().entry(ix).or_default() += x;
                            }
                        }
                        let mut out = M::<_, M<usize, i64>>::new();
                        for (col, r) in cols {
                            for (ix, x) in read(&r, (slot % 5) as usize) {
                                *out.entry(ix).or_default().entry(col).or_default() += x;
                            }
                        }

                        for row in out.into_values() {
                            let mut z = basis
                                .iter()
                                .map(|u| row.iter().map(|(&i, &c)| c * u[i]).sum::<i64>() % P)
                                .collect::<Vec<_>>();
                            for j in 0..z.len() {
                                if z[j] == 0 {
                                    continue;
                                }
                                let c = z[j];
                                if let Some(y) = pl.get(&j) {
                                    for k in j..z.len() {
                                        z[k] = (z[k] - c * y[k]) % P
                                    }
                                } else {
                                    for t in &mut z {
                                        *t = *t * inv(c) % P
                                    }
                                    pl.insert(j, z);
                                    break;
                                }
                            }
                        }
                    }
                }
                println!("slot {slot} remaining {}", basis.len() - pl.len());
            }

            assert_eq!(pl.len() + 1, basis.len());
            let mut sol = vec![0; basis.len()];
            sol[(0..basis.len()).find(|j| !pl.contains_key(j)).unwrap()] = 1;
            for (&j, row) in pl.iter().rev() {
                sol[j] = -row.iter().zip(&sol).map(|(x, y)| x * y).sum::<i64>() % P;
            }

            let raw: Vec<i64> = (0..b.len())
                .map(|i| basis.iter().zip(&sol).map(|(v, y)| v[i] * y).sum::<i64>() % P)
                .collect();
            let lift = |x: i64, d: i64| (x * d + P / 2).rem_euclid(P) - P / 2;
            let mult = (1..=4096)
                .min_by_key(|&d| raw.iter().map(|&x| lift(x, d).abs()).max().unwrap())
                .unwrap();
            let ans: Vec<_> = raw.iter().map(|&x| lift(x, mult)).collect();
            println!(
                "scale {mult} max {}",
                ans.iter().map(|x| x.abs()).max().unwrap()
            );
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

            for row in rows.values() {
                assert_eq!(row.iter().map(|(&j, &x)| x * ans[j]).sum::<i64>(), 0);
            }
            let mut count = [0; 5];
            let mut z = M::new();
            for (i, &(m, ff)) in b.iter().enumerate() {
                let x = ans[i];
                if x == 0 {
                    continue;
                }
                let f = ff & 511;
                let k = f.count_ones();
                assert!(k == 2 || k == 3);
                count[k as usize] += 1;
                for a in 0..16 {
                    if m >> a & 1 == 0 {
                        continue;
                    }
                    for h in [0usize, 1] {
                        let id = if h == 0 { k } else { 0 };
                        for (key, c) in read(&Row::from([((a, f), 1)]), h) {
                            *z.entry((h, id, m ^ (1 << a), key)).or_insert(0i128) +=
                                i128::from(x * sgn(m, a)) * i128::from(c);
                        }
                    }
                }
            }
            println!(
                "support {count:?} simple {} outputs {}",
                rows.len(),
                z.len()
            );
            assert!(count[2] > 0 && count[3] > 0);
            println!(
                "nonzero S outputs {}",
                z.iter().filter(|(k, x)| k.0 == 0 && **x != 0).count()
            );
            assert!(z.iter().all(|(k, &x)| k.0 == 0 || x == 0));
            println!("verified");
        }
    }
}
