use std::collections::BTreeMap as M;
type W = [i32; 4];
const P: i64 = 1000000009;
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
    for k in [9] {
        println!("length {k}");
        let forms: Vec<_> = (0u32..512).filter(|m| m.count_ones() <= 4).collect();
        let mut n = 0;
        for v in [[3, 3, 3, 3]] {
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
                let den = (1..=20000i64)
                    .find(|&d| {
                        z.iter().all(|x| {
                            let n = (x * d).rem_euclid(P);
                            n.min(P - n) <= 100000
                        })
                    })
                    .expect("scale");
                for x in &mut z {
                    *x = (*x * den + P / 2).rem_euclid(P) - P / 2
                }
                assert_eq!(z[j], den);
                for row in orig.values() {
                    assert_eq!(0, row.iter().map(|(&i, &c)| z[i] * c).sum::<i64>());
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

            type Axis = (usize, u32, u32);
            // Each row of K is a mandatory relation on S x W0.
            // Keep the top factors contravariant to the coefficient variables.
            let mut relations = M::<u32, M<Axis, i64>>::new();
            for (i, &(m, f)) in b.iter().enumerate() {
                for a in (1u32..16).step_by(2) {
                    let r = (15 - a) | 1;
                    assert_eq!(r & 1, 1);
                    if m >> r & 1 != 0 {
                        continue;
                    }
                    let sign = sgn(m, r) * sg(a & 10);
                    for (t, y) in basis.iter().enumerate() {
                        if y[i] != 0 {
                            relations
                                .entry(m | 1 << r)
                                .or_default()
                                .insert((t, a, f), sign * y[i]);
                        }
                    }
                }
            }
            for w in [[4, 2, 2, 0]] {
                let mut idx = M::new();
                let mut inc = M::<(u32, Axis), (usize, i64)>::new();
                for (t, &j) in spec.iter().enumerate() {
                    for f in 0u32..512 {
                        if f.count_ones() != j {
                            continue;
                        }
                        for a in 0..16 {
                            for c in 0..a {
                                if plus(plus(wt(a), wt(c)), weight(f, axis)) != w {
                                    continue;
                                }
                                let i = idx.len();
                                idx.insert((a, c, t, f), i);
                                inc.insert((a, (t, c, f)), (i, 1));
                                inc.insert((c, (t, a, f)), (i, -1));
                            }
                        }
                    }
                }
                let mut cols = vec![];
                let mut seen = 0;
                // Close the relation space under even lifts of signed coordinate
                // flips. Spin image of g_i+g^i acts by swapping i and its mate,
                // and negating the remaining seven axes in dimension nine.

                let mut seeds = M::<W, M<usize, Sparse>>::new();
                let mut reduced = M::<W, M<usize, Sparse>>::new();
                let mut acts = 0;
                for bits in 0..16 {
                    for row in relations.values() {
                        let mut col = Sparse::new();
                        let mut ww = None;
                        for (&(t, mut a, mut f), &x) in row {
                            let mut sign = 1;
                            for l in 0..4 {
                                if bits >> l & 1 == 0 {
                                    continue;
                                }
                                sign *= sgn(a, l);
                                a ^= 1 << l;
                                let mut temp = 0u32;
                                for z in (0..9).rev() {
                                    if f >> z & 1 == 0 {
                                        continue;
                                    }
                                    let i = if z == l || z == l + 4 {
                                        z ^ 4
                                    } else {
                                        sign *= -1;
                                        z
                                    };
                                    sign *= sgn(temp, i);
                                    temp |= 1 << i;
                                }
                                f = temp;
                            }

                            let y = plus(wt(a), weight(f, axis));
                            assert!(ww.is_none() || ww == Some(y));
                            ww = Some(y);
                            col.insert((t * 16 + a as usize) * 512 + f as usize, x * sign);
                        }
                        let y = ww.unwrap();
                        if (0..16).any(|c| {
                            plus(plus(w, wt(c)), y.map(|x| -x))
                                .iter()
                                .map(|x| x.abs())
                                .sum::<i32>()
                                <= 4
                        }) {
                            insert(seeds.entry(y).or_default(), col, &mut seen);
                        }
                    }
                }
                for left in [2, 1, 0] {
                    let mut layer = M::new();
                    for (y, group) in seeds {
                        for col in group.into_values() {
                            if (0..16).any(|c| plus(w, wt(c)) == y) {
                                insert(reduced.entry(y).or_default(), col.clone(), &mut seen);
                            }
                            if left == 0 {
                                continue;
                            }
                            for l in 0..8 {
                                let z = plus(y, axis(l));
                                if !(0..16).any(|c| {
                                    plus(plus(w, wt(c)), z.map(|x| -x))
                                        .iter()
                                        .map(|x| x.abs())
                                        .sum::<i32>()
                                        <= 2 * (left - 1)
                                }) {
                                    continue;
                                }
                                let mut out = Sparse::new();
                                acts += 1;
                                for (&id, &x) in &col {
                                    let (t, a, f) =
                                        (id / 8192, (id / 512 % 16) as u32, (id % 512) as u32);
                                    let (aa, c) = op(a, l);
                                    if c != 0 {
                                        *out.entry((t * 16 + aa as usize) * 512 + f as usize)
                                            .or_default() += x * sg(a) * c;
                                    }
                                    for (src, dst, d) in [(8, l, 2), (l ^ 4, 8, -1)] {
                                        if f >> src & 1 == 0 || f >> dst & 1 != 0 {
                                            continue;
                                        }
                                        let g = f ^ (1 << src);
                                        *out.entry(
                                            (t * 16 + a as usize) * 512 + (g | (1 << dst)) as usize,
                                        )
                                        .or_default() += x * d * sgn(f, src) * sgn(g, dst);
                                    }
                                }
                                for x in out.values_mut() {
                                    *x %= P
                                }

                                insert(layer.entry(z).or_insert_with(M::new), out, &mut seen);
                            }
                        }
                    }
                    seeds = layer;
                }
                println!(
                    "relations {} actions {acts} visits {seen}",
                    reduced.values().map(|q| q.len()).sum::<usize>()
                );
                for c in 0..16 {
                    let Some(rr) = reduced.get(&plus(w, wt(c ^ 15))) else {
                        continue;
                    };
                    for row in rr.values() {
                        let mut col = Sparse::new();
                        for (&id, &x) in row {
                            let (t, a, f) = (id / 8192, (id / 512 % 16) as u32, (id % 512) as u32);
                            if let Some(&(i, s)) = inc.get(&(c, (t, a, f))) {
                                col.insert(i, s * x);
                            }
                        }
                        if !col.is_empty() {
                            cols.push(col);
                        }
                    }
                }
                let mut piv = M::new();
                cols.sort_by_key(|x| x.len());
                for col in cols {
                    insert(&mut piv, col, &mut seen);
                }
                println!(
                    "head {v:?} w {w:?} raw {} rank {} visited {seen}",
                    idx.len(),
                    piv.len()
                );
                if w[1] == 4 {
                    assert_eq!(idx.len(), piv.len());
                    continue;
                }
                // V4 is now forbidden. Insert all traceless four-form spinors at
                // the required weight on either input of the alternating form.
                let before = piv.len();
                for c in 0..16 {
                    for a in 0..16 {
                        for f in 0u32..512 {
                            if f.count_ones() != 4 || plus(plus(wt(a), wt(c)), weight(f, axis)) != w
                            {
                                continue;
                            }
                            let image = residual(&Row::from([((a, f), 1)]), &[24, 15, 8, 3]);
                            for (t, &j) in spec.iter().enumerate() {
                                if j != 4 {
                                    continue;
                                }
                                let mut col = Sparse::new();
                                for (&(d, h), &x) in &image {
                                    if d == c {
                                        continue;
                                    }
                                    let &(i, sign) = inc.get(&(c, (t, d, h))).unwrap();
                                    col.insert(i, sign * x % P);
                                }
                                insert(&mut piv, col, &mut seen);
                            }
                        }
                    }
                }
                println!(
                    "no V4 {} gain {} visited {seen}",
                    piv.len(),
                    piv.len() - before
                );
                assert_eq!(idx.len(), piv.len());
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
