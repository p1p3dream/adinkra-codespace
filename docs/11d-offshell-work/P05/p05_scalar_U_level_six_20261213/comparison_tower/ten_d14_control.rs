use std::collections::BTreeMap as M;
type W = [i32; 4];
const P: i64 = 1000003;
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

fn fact(t: u32) -> i64 {
    (1..=t as i64).product()
}
fn block(s: u32, f: u32, r: u32, target: u32) -> Row {
    let j = f.count_ones();
    let mut y = Row::from([((s, f), 1)]);
    for side in [0, 1] {
        for _ in r..if side == 0 { j } else { target } {
            let mut z = Row::new();
            for (&(b, g), &v) in &y {
                for i in 0..=8 {
                    if (g >> i & 1) == side {
                        continue;
                    }
                    let (a, c) = op(b, if side == 0 || i == 8 { i } else { i ^ 4 });
                    if c != 0 {
                        *z.entry((a, g ^ (1 << i))).or_default() +=
                            v * c * sgn(g, i) * if side == 1 && i != 8 { 2 } else { 1 };
                    }
                }
            }
            z.retain(|_, v| *v != 0);
            y = z;
        }
    }
    let d = fact(j - r) * fact(target - r);
    for val in y.values_mut() {
        *val *= 576 / d;
    }
    y
}
fn main() {
    for k in [11] {
        println!("length {k}");
        let forms: Vec<_> = (0u32..512).filter(|m| m.count_ones() <= 4).collect();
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
                        b.push((m, f));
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

            let orig = rows.clone();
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
                    z[i] = -y.iter().map(|(&p, &t)| t * z[p] % P).sum::<i64>() % P
                }
                basis.push(z);
            }
            println!(
                "v {v:?} cols {} free {} visits {visits}",
                b.len(),
                basis.len()
            );

            let spec: Vec<_> = basis
                .iter()
                .map(|y| {
                    let j = b[y.iter().position(|&x| x != 0).unwrap()].1.count_ones();
                    assert!(b
                        .iter()
                        .zip(y)
                        .all(|(k, c)| *c == 0 || k.1.count_ones() == j));
                    j
                })
                .collect();
            let mut wedge = M::<u32, M<(u32, u32), Vec<(usize, i64)>>>::new();
            for (i, &(m, f)) in b.iter().enumerate() {
                for r in (1..16).step_by(2) {
                    if m >> r & 1 != 0 {
                        continue;
                    }
                    let (s, d) = (16 - r, 1);
                    let sign = d * sg(s & 10) * sgn(m, r);
                    for (t, z) in basis.iter().enumerate() {
                        if z[i] != 0 {
                            wedge
                                .entry(m | (1 << r))
                                .or_default()
                                .entry((s, f))
                                .or_default()
                                .push((t, z[i] * sign));
                        }
                    }
                }
            }
            let p = basis.len();
            // Seed four spaces: F for the forward transpose; O and the nine
            // rotated F channels are simultaneous constraints on dual kernels.
            let mut probes = vec![];
            if true {
                for ch in 0..=4 {
                    let mut occ = M::new();
                    for (i, &(m, f)) in b.iter().enumerate() {
                        if f.count_ones() < ch {
                            continue;
                        }
                        for r in 0..16 {
                            if m >> r & 1 == 0 {
                                continue;
                            }
                            for (t, u) in basis.iter().enumerate() {
                                if u[i] != 0 {
                                    occ.entry(m ^ (1 << r))
                                        .or_insert_with(M::new)
                                        .entry((r, f))
                                        .or_insert_with(Vec::new)
                                        .push((t, u[i] * sgn(m, r)));
                                }
                            }
                        }
                    }
                    let mut raw = M::new();
                    let mut dual = M::new();
                    let mut forward = M::new();
                    let mut cache = M::new();
                    for slot in (0..=10).rev() {
                        let data = if slot == 0 { &occ } else { &wedge };
                        for group in data.values() {
                            let mut output = M::new();
                            for (&(s, f), terms) in group {
                                if f.count_ones() < ch {
                                    continue;
                                }
                                let (a, d) = if slot < 2 { (s, 1) } else { op(s, slot - 2) };
                                if d == 0 {
                                    continue;
                                }
                                for (&ix, &c) in cache
                                    .entry((a, f))
                                    .or_insert_with(|| project(a, f, ch))
                                    .iter()
                                {
                                    let row = output.entry(ix).or_insert_with(|| vec![0i64; p]);
                                    for &(t, x) in terms {
                                        row[t] = (row[t] + d * x * (c % P)) % P;
                                    }
                                }
                            }
                            for row in output.into_values() {
                                if slot == 0 {
                                    compress(&mut raw, row.clone());
                                }
                                if slot == 1 {
                                    compress(&mut forward, row)
                                } else {
                                    compress(&mut dual, row)
                                }
                            }
                        }
                    }
                    probes.push((ch, raw, dual, forward));
                }
            }

            for supp in [0b10011, 0b01111] {
                for (ch, raw, dual, forward) in &probes {
                    if *ch == 0 || supp == 15 && *ch > 2 {
                        continue;
                    }
                    let cols = (0..p)
                        .filter(|&i| spec[i] >= *ch && supp >> spec[i] & 1 == 1)
                        .collect::<Vec<_>>();
                    if cols.len() == 0 {
                        continue;
                    }
                    let mut ranks = vec![];
                    for matrix in [raw, dual, forward] {
                        let mut u = M::new();
                        for row in matrix.values() {
                            compress(&mut u, cols.iter().map(|&i| row[i]).collect())
                        }
                        ranks.push(u.len());
                    }
                    assert_eq!(ranks[1], cols.len());
                    println!(
                        "support {supp} V{ch} occ,combined,F {ranks:?} /{}",
                        cols.len()
                    );
                }
            }
        }
    }
}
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

fn compress(u: &mut M<usize, Vec<i64>>, mut row: Vec<i64>) {
    for x in &mut row {
        *x %= P
    }
    for j in 0..row.len() {
        let c = row[j];
        if c == 0 {
            continue;
        }
        if let Some(y) = u.get(&j) {
            for (x, t) in row.iter_mut().zip(y) {
                *x = (*x - c * t) % P;
            }
        } else {
            let d = inv(c);
            for x in &mut row {
                *x = *x * d % P
            }
            u.insert(j, row);
            break;
        }
    }
}

// Project on degree j before contractions: EC spectrum (j-r)(10-j-r).
fn project(s: u32, f: u32, i: u32) -> Row {
    let j = f.count_ones();
    let mut t = Row::from([((s, f), 1)]);
    for r in (0..=j).rev().filter(|&r| r != i) {
        let mut a = lc(&t);
        for (&ix, &v) in &t {
            *a.entry(ix).or_default() -= v * i64::from((j - r) * (10 - j - r));
        }
        a.retain(|_, v| {
            *v %= P;
            *v != 0
        });
        t = a;
    }
    for _ in i..j {
        let mut a = Row::new();
        for (&(s, f), &v) in &t {
            for axis in 0..9 {
                if f >> axis & 1 == 1 {
                    let (z, d) = op(s, axis);
                    *a.entry((z, f ^ (1 << axis))).or_insert(0) += v * d * sgn(f, axis);
                }
            }
        }
        a.retain(|_, v| {
            *v %= P;
            *v != 0
        });
        t = a;
    }
    t
}
