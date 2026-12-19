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
        *val = *val * inv(d) % P;
    }
    y
}
fn main() {
    let k = 9;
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
                let (s, d) = op(15 - r, 0);
                let sign = d * sg(r & 10) * sgn(m, r);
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
        let mut systems = vec![];
        for target in (0..=4u32).rev() {
            let mut vars = vec![];
            let mut idx = M::new();
            for (t, &j) in spec.iter().enumerate() {
                for r in 0..=target.min(j) {
                    idx.insert((t, r), vars.len());
                    vars.push((t, r));
                }
            }
            let len = vars.len();
            let mut piv = M::<usize, Vec<i64>>::new();
            let mut put = |mut row: Vec<i64>| {
                for x in &mut row {
                    *x %= P
                }
                for j in 0..row.len() {
                    let c = row[j];
                    if c == 0 {
                        continue;
                    }
                    if let Some(y) = piv.get(&j) {
                        for i in j..len {
                            row[i] = (row[i] - c * y[i]) % P;
                        }
                    } else {
                        let d = inv(c);
                        for x in &mut row {
                            *x = *x * d % P;
                        }
                        piv.insert(j, row);
                        break;
                    }
                }
            };
            let mut diag = vec![];
            for (t, &j) in spec.iter().enumerate() {
                for d in 0..=target.min(j) {
                    if (target + j - 2 * d) % 4 >= 2 {
                        continue;
                    }
                    let mut row = vec![0; len];
                    for r in 0..=d {
                        row[idx[&(t, r)]] = fact(d) / fact(r) / fact(d - r);
                    }
                    if j == target && d == j {
                        diag.push((t, row))
                    } else {
                        put(row)
                    }
                }
            }
            let mut cache = M::new();
            let mut count = 0usize;
            for group in wedge.values() {
                let mut out = M::<(u32, u32), Vec<i64>>::new();
                for (&(s, f), vals) in group {
                    for r in 0..=target.min(f.count_ones()) {
                        let image = cache
                            .entry((s, f, r))
                            .or_insert_with(|| block(s, f, r, target));
                        for (&ix, &coeff) in image.iter() {
                            let row = out.entry(ix).or_insert_with(|| vec![0; len]);
                            for &(t, x) in vals {
                                row[idx[&(t, r)]] += x * coeff;
                            }
                        }
                    }
                }
                for row in out.into_values() {
                    count += 1;
                    put(row);
                }
            }
            drop(put);

            println!("target {target} rows {count} vars {len} rank {}", piv.len());
            systems.push((target, vars, idx, diag, piv));
        }
        let p = basis.len();
        for supp in [
            31, 23, 27, 25, 19, 17, 16, 15, 30, 29, 28, 26, 24, 22, 21, 20, 18,
        ] {
            println!("support {supp}");
            let mut readout = M::<usize, Vec<i64>>::new();
            for (j, &s) in spec.iter().enumerate() {
                if (supp >> s) & 1 == 0 {
                    let mut r = vec![0; p];
                    r[j] = 1;
                    readout.insert(j, r);
                }
            }

            for iter in 0..=p {
                let mut next = readout.clone();
                let mut dims = [0; 5];
                for (target, vars, idx, diag, rows) in &systems {
                    if supp >> target & 1 == 0 {
                        continue;
                    }
                    let len = vars.len();
                    let mut piv = rows.clone();
                    for (&t, row) in &readout {
                        for r in 0..=(*target).min(spec[t]) {
                            let mut y = vec![0; len];
                            for (l, &c) in row.iter().enumerate() {
                                if c != 0 {
                                    y[idx[&(l, r)]] = c;
                                }
                            }
                            put(&mut piv, y);
                        }
                    }
                    let mut projected = M::<usize, Vec<i64>>::new();
                    for j in 0..len {
                        if piv.contains_key(&j) {
                            continue;
                        }
                        let mut z = vec![0; len];
                        z[j] = 1;
                        for (&a, row) in piv.iter().rev() {
                            z[a] = -row.iter().zip(&z).map(|(x, y)| x * y).sum::<i64>() % P;
                        }
                        let mut y = vec![0; p];
                        for (t, r) in diag {
                            y[*t] = r.iter().zip(&z).map(|(x, y)| x * y).sum::<i64>() % P;
                        }
                        put(&mut projected, y);
                    }
                    dims[*target as usize] = projected.len();
                    for (j, &s) in spec.iter().enumerate() {
                        if s != *target || projected.contains_key(&j) {
                            continue;
                        }
                        let mut y = vec![0; p];
                        y[j] = 1;
                        for (&a, row) in projected.iter().rev() {
                            y[a] = -row.iter().zip(&y).map(|(x, y)| x * y).sum::<i64>() % P;
                        }
                        put(&mut next, y);
                    }
                }
                println!(
                    "step {iter} dims {dims:?}, annihilator {}/{}",
                    next.len(),
                    p
                );
                if next.len() == readout.len() || next.len() == p {
                    println!("end {supp} {dims:?}");
                    break;
                }
                readout = next;
            }
        }
    }
}
fn put(piv: &mut M<usize, Vec<i64>>, mut row: Vec<i64>) {
    for j in 0..row.len() {
        let c = row[j];
        if c == 0 {
            continue;
        }
        if let Some(y) = piv.get(&j) {
            for i in j..row.len() {
                row[i] = (row[i] - c * y[i]) % P;
            }
        } else {
            let d = inv(c);
            for x in &mut row {
                *x = *x * d % P;
            }
            piv.insert(j, row);
            break;
        }
    }
}
