use std::collections::BTreeMap as M;
type W = [i32; 4];
const P: i64 = 1000000007;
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
fn main() {
    for k in [11] {
        println!("length {k}");
        let forms: Vec<_> = (0u32..512).filter(|m| m.count_ones() <= 3).collect();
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

            assert_eq!(spec, [3, 2, 3, 0, 2, 1, 3, 3]);

            let mut high = Pair::new();
            for (i, &k) in b.iter().enumerate() {
                let h = 2 * basis[1][i] + basis[4][i] + 6 * basis[2][i] + basis[6][i] - basis[7][i];
                if h != 0 {
                    high.insert(k, h);
                }
            }
            orbit(high);
        }
    }
}
type Pair = M<(u32, u32), i64>;
fn lower(v: &Pair, j: u32) -> Pair {
    let mut w = Pair::new();
    for (&(m, f), &h) in v {
        for a in 0..16 {
            if m >> a & 1 == 0 {
                continue;
            }
            let (c, d) = op(a, j + 4);
            let (z, e) = op(c, if j == 3 { 8 } else { j + 1 });
            if d * e == 0 || m >> z & 1 == 1 {
                continue;
            }
            let k = m ^ (1 << a);
            *w.entry((k | (1 << z), f)).or_default() += h * sgn(m, a) * sgn(k, z) * d * e;
        }
        for (a, z, d) in if j == 3 {
            [(3, 8, 1), (8, 7, -2)]
        } else {
            [(j, j + 1, 1), (j + 5, j + 4, -1)]
        } {
            if f >> a & 1 == 0 || f >> z & 1 == 1 {
                continue;
            }
            let k = f ^ (1 << a);
            *w.entry((m, k | (1 << z))).or_default() += h * sgn(f, a) * sgn(k, z) * d;
        }
    }
    w.retain(|_, c| *c != 0);
    w
}
fn keep(m: &mut M<(u32, u32), Pair>, mut v: Pair) -> bool {
    while let Some((&idx, &x)) = v.first_key_value() {
        let x = x % P;
        if x == 0 {
            v.remove(&idx);
            continue;
        }
        if let Some(z) = m.get(&idx) {
            for (i, c) in z {
                let p = v.entry(*i).or_default();
                *p = (*p - x * c) % P;
            }
        } else {
            let r = inv(x);
            for t in v.values_mut() {
                *t = (*t % P) * r % P
            }
            m.insert(idx, v);
            return true;
        }
    }
    false
}
fn test(d: u32, a: u32, c: u32, e: u32, mut f: u32, x: u32, y: u32) -> i64 {
    let l = f.count_ones();
    let mut vs = vec![a];
    if d >= 2 {
        vs.push(c)
    }
    if d == 3 && l == 2 {
        vs.push(e)
    }
    let mut factor = 1;
    for u in if d == 1 {
        vec![a]
    } else if d == 3 && l == 3 {
        vec![a, c, e]
    } else {
        vec![a, c]
    } {
        let m = u ^ 4;
        if f >> m & 1 == 0 {
            return 0;
        }
        factor *= sgn(f, m);
        f ^= 1 << m;
    }
    vs.extend((0..9).filter(|&j| f >> j & 1 == 1));
    factor * form(x, y, &vs)
}
fn orbit(h: Pair) {
    let mut m = M::new();
    let mut q = std::collections::VecDeque::new();
    q.push_back(h);
    let mut piv = [M::new(), M::new(), M::new()];
    let mut hits = [0; 3];
    while let Some(v) = q.pop_front() {
        if !keep(&mut m, v.clone()) {
            continue;
        }
        assert!(m.len() <= 672);
        for d in 1..=3 {
            let mut r = M::<u32, Vec<i64>>::new();
            for (&(s, f), &h) in &v {
                if f >> 4 & 1 == 0 {
                    continue;
                }
                for x in 0..16 {
                    if s >> x & 1 == 0 {
                        continue;
                    }
                    let n = s ^ (1 << x);
                    for y in 0..x {
                        if n >> y & 1 == 0 {
                            continue;
                        }
                        let z = h * sgn(s, x) * sgn(n, y) * test(d, 0, 1, 2, f, x, y);
                        if z != 0 {
                            r.entry(n ^ (1 << y)).or_insert_with(|| vec![0; 2])
                                [f.count_ones() as usize - 2] += z;
                        }
                    }
                }
            }
            let i = d as usize - 1;
            for a in r.into_values() {
                if a == [0, 0] {
                    continue;
                }
                hits[i] += 1;
                if piv[i].is_empty() {
                    println!("read {d} {a:?}")
                }
                compress(&mut piv[i], a.clone());
                let t = [18, -90, -4][i];
                assert_eq!(a[0] * t, a[1], "d={d} {a:?}");
            }
        }
        if m.len() == 672 {
            break;
        }
        for j in 0..4 {
            let y = lower(&v, j);
            if !y.is_empty() {
                q.push_back(y)
            }
        }
    }
    println!(
        "basis {} ranks {:?} hits {hits:?}",
        m.len(),
        piv.map(|p| p.len())
    );
    assert_eq!(m.len(), 672);
}
