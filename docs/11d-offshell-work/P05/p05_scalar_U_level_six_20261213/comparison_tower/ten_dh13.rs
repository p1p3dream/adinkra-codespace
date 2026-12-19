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

    let mut eq: [Vec<Vec<i64>>; 3] = Default::default();
    for slot in 0..11u32 {
        let dir = u32::from(slot == 0);
        let mut table = M::<(u32, u32, u32), Vec<i64>>::new();
        for (i, &(m, s, f)) in b.iter().enumerate() {
            if basis.iter().all(|v| v[i] == 0) {
                continue;
            }
            for ax in 0..8 {
                if f >> ax & 1 == 0 || (s >> (ax % 4) & 1) == ax / 4 {
                    continue;
                }
                let other = f ^ (1 << ax);
                if other >> (ax ^ 4) & 1 != 0 {
                    continue;
                }
                let j = other.trailing_zeros();
                if j == 8 {
                    continue;
                }
                for out in 1u32..256 {
                    if out == 0
                        || other != 0 && out & other == 0
                        || out & (out >> 4) != 0
                        || (out | out >> 4) >> (ax % 4) & 1 == 1
                        || out.count_ones() > 3
                    {
                        continue;
                    }
                    let mut z = s;
                    let mut d = sgn(f, ax) * if j < 8 { sgn(out, j) } else { 1 };
                    for u in (0..8).rev() {
                        if out >> u & 1 != 0 && u != j {
                            let (a, c) = op(z, u ^ 4);
                            z = a;
                            d *= c;
                        }
                    }
                    let (z, c) = op(z, ax ^ 4);
                    d *= c;
                    let (a, c) = if slot < 2 {
                        (15 - z, 1)
                    } else {
                        let i = slot - 2;
                        op(15 - z, if i < 8 { i ^ 4 } else { 8 })
                    };
                    d *= c;
                    if d == 0 || (dir == 0 && a % 2 == 0) {
                        continue;
                    }
                    let r = if dir == 1 { a } else { 16 - a };
                    if m >> r & 1 != dir {
                        continue;
                    }
                    d *= sg(z & 10) * sg((1 - dir) * (a & 10)) * sgn(m, r);
                    let row = table
                        .entry((ax, out, m ^ 1 << r))
                        .or_insert_with(|| vec![0; free.len()]);
                    for (j, v) in basis.iter().enumerate() {
                        row[j] = (row[j] + d * v[i]) % P
                    }
                }
            }
        }
        for ((_, out, _), row) in table {
            if slot != 1 {
                eq[out.count_ones() as usize - 1].push(row)
            }
        }
    }

    for (j, r) in eq.iter().enumerate() {
        let mut piv = M::new();
        reduce(&mut piv, r);
        let mut z = M::new();
        let mut w = M::new();
        for row in piv.values() {
            reduce(&mut z, &[row[..start].to_vec()]);
            reduce(&mut w, &[row[start..].to_vec()]);
        }
        println!(
            "H{} rows {} joint {}/{} Z {}/{} W {}/{}",
            j + 2,
            r.len(),
            piv.len(),
            free.len(),
            z.len(),
            start,
            w.len(),
            free.len() - start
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
        trial(10, t, 2, 0)
    }
}
