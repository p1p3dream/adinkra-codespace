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

fn trial(k: u32, t: W, h: u32, forbidden: u32) {
    let mut b = vec![];
    for m in 0u32..65536 {
        if m.count_ones() != k || m & forbidden != 0 {
            continue;
        }
        for f in 0u32..512 {
            if f != 0 && f.count_ones() != h {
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

    let mut eq: [Vec<Vec<i64>>; 18] = Default::default();
    for dir in [0, 1] {
        let mut raw = M::<(u32, u32, u32), Vec<i64>>::new();
        let eq = &mut eq[dir as usize * 9..];
        for (i, &(m, s, f)) in b.iter().enumerate() {
            if basis.iter().all(|v| v[i] == 0) {
                continue;
            }
            for r in 0..16u32 {
                if (m >> r & 1) != dir {
                    continue;
                }
                let (a, d) = if dir == 1 { (r, 1) } else { op(15 - r, 0) };
                if d == 0 {
                    continue;
                }
                let mut add = |fix: u32, out: u32, c: i64| {
                    let key = (fix, out, m ^ (1 << r));
                    let z = raw.entry(key).or_insert_with(|| vec![0; free.len()]);
                    for (j, v) in basis.iter().enumerate() {
                        z[j] = (z[j]
                            + c * d * sgn(m, r) * if dir == 1 { 1 } else { sg(r & 10) } * v[i])
                            % P
                    }
                };
                if f == 0 {
                    for out in 0u32..256 {
                        if out & (out >> 4) != 0 || out.count_ones() < 2 {
                            continue;
                        }
                        let mut p = a;
                        let mut c = sg(s & 10);
                        for j in 0..8 {
                            if out >> j & 1 == 1 {
                                let (q, y) = op(p, j ^ 4);
                                c *= y;
                                p = q;
                            }
                        }
                        if p + s == 15 && c != 0 {
                            add(0, out, c)
                        }
                    }
                    continue;
                }
                if f < 256 && f & (f >> 4) == 0 && s + a == 15 {
                    add(0, f, sg(s & 10));
                }
                if f < 256 && f & (f >> 4) == 0 {
                    for j in 0..8 {
                        let v = f | (1 << j);
                        if v.count_ones() != 3 || v & (v >> 4) != 0 {
                            continue;
                        }
                        let (p, x) = op(a, j ^ 4);
                        if p + s == 15 && x != 0 {
                            add(0, v, x * sg(s & 10) * sgn(f, j));
                        }
                        for l in 0..j {
                            let w = v | (1 << l);
                            if w.count_ones() != 4 || w & (w >> 4) != 0 {
                                continue;
                            }
                            let (q, y) = op(p, l ^ 4);
                            if q + s == 15 && x * y != 0 {
                                add(0, w, x * y * sg(s & 10) * sgn(f, j) * sgn(f, l));
                            }
                        }
                    }
                }
                // Two-axis trace from invariant pairing, not compact ordering
                if h == 2 && f < 256 && f & (f >> 4) == 0 {
                    let bits = f | f >> 4;
                    let bits = bits & 15;
                    if (a & bits) == f & 15 && (s & bits) == f & 15 {
                        let mut z = a;
                        let mut sign = sg(s & 10);
                        for j in 0..8 {
                            if f >> j & 1 == 1 {
                                let (t, c) = op(z, j ^ 4);
                                z = t;
                                sign *= c;
                            }
                        }
                        if z + s == 15 {
                            add(f, 0, sign);
                        }
                        for j in 0..8 {
                            if (bits >> (j % 4)) & 1 == 1 {
                                continue;
                            }
                            let (y, c) = op(z, j);
                            if y + s == 15 && c != 0 {
                                add(f, 1 << j, sign * c)
                            }
                        }
                        let p = (a & !bits).min(s & !bits);
                        let q = (a & !bits).max(s & !bits);
                        add(f, 1024 + 16 * p + q, 1);
                    }
                }
                // Move blade to the other input using self-adjoint gammas.
                for ax in 0..8 {
                    if f >> ax & 1 == 0
                        || a >> (ax % 4) & 1 == ax / 4
                        || s >> (ax % 4) & 1 == ax / 4
                    {
                        continue;
                    }
                    let rem = f ^ (1 << ax);
                    if rem >= 256 || rem >> (ax ^ 4) & 1 != 0 {
                        continue;
                    }
                    let (y, e) = op(a, ax ^ 4);
                    for blade in 0u32..256 {
                        if blade & (blade >> 4) != 0
                            || blade & (rem | rem >> 4 | rem << 4) != 0
                            || blade >> ax & 1 != 0
                            || blade >> (ax ^ 4) & 1 != 0
                        {
                            continue;
                        }
                        let out = blade | rem;
                        if out == 0 || out.count_ones() > 3 {
                            continue;
                        }
                        let mut z = y;
                        let mut sign = sg(s & 10) * e * sgn(f, ax);
                        for j in 0..8 {
                            if blade >> j & 1 == 1 {
                                let (t, c) = op(z, j ^ 4);
                                z = t;
                                sign *= c * sg(rem >> (j + 1));
                            }
                        }
                        if z + s == 15 && sign != 0 {
                            add(1 << ax, out, sign)
                        }
                    }
                }
            }
        }
        for ((fix, out, _), v) in raw {
            let j = if fix == 0 {
                4 + out.count_ones() as usize
            } else if fix.count_ones() == 2 {
                if out == 0 {
                    0
                } else if out >= 1024 {
                    2
                } else {
                    1
                }
            } else {
                2 + out.count_ones() as usize
            };
            eq[j].push(v)
        }
    }
    let mut blocks = vec![];
    for rs in &eq {
        let mut p = M::new();
        reduce(&mut p, rs);
        blocks.push(p.into_values().collect::<Vec<_>>())
    }
    let mut pin = vec![];
    for i in 0..b.len() {
        if b[i].2 != 0 {
            pin.push(basis.iter().map(|v| v[i]).collect::<Vec<_>>())
        }
    }
    for j in [6, 7, 8] {
        let mut p = M::new();
        reduce(&mut p, &blocks[1]);
        reduce(&mut p, &blocks[3]);
        let n = p.len();
        reduce(&mut p, &blocks[j]);
        let c = p.len();
        reduce(&mut p, &pin);
        println!(
            "F4420+F4200 {n} plus {j} {c}/{} adding W coefficients rank {} gain {}",
            free.len(),
            p.len(),
            p.len() - c
        );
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
        for h in [2] {
            trial(10, t, h, 0)
        }
    }
}
