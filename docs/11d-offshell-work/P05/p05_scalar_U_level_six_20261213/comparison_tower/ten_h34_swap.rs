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
type T = (u32, u32, u32);
type U = M<T, i64>;
fn act(u: &U) -> U {
    let mut out = U::new();
    for (&(r, s, f), &x) in u {
        for ((q, g), d) in lc(&M::from([((s, f), x)])) {
            *out.entry((r, q, g)).or_default() += d;
        }
    }
    out.retain(|_, z| *z != 0);
    out
}
fn shift(u: &U, k: i64) -> U {
    let mut y = act(u);
    for (&t, &v) in u {
        *y.entry(t).or_default() -= k * v;
    }
    y.retain(|_, z| *z != 0);
    y
}
fn flip(u: &U) -> U {
    u.iter().map(|(&(r, s, f), &x)| ((s, r, f), x)).collect()
}
fn raise(u: &U, j: u32) -> U {
    let mut y = U::new();
    for (&(r, s, f), &x) in u {
        for a in 0..2 {
            let (c, d) = op(if a == 0 { r } else { s }, if j == 3 { 8 } else { j + 5 });
            let (z, e) = op(c, j);
            *y.entry(if a == 0 { (z, s, f) } else { (r, z, f) })
                .or_default() += x * d * e;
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
            *y.entry((r, s, h | (1 << z))).or_default() += x * d * sgn(f, a) * sgn(h, z);
        }
    }
    y.retain(|_, z| *z != 0);
    y
}
fn main() {
    for v in [[4, 2, 2, 0], [4, 2, 2, 2]] {
        let mut b = vec![];
        for f in 0u32..512 {
            if f.count_ones() != 3 {
                continue;
            }
            for r in 0..16 {
                for s in 0..16 {
                    if plus(plus(wt(r), wt(s)), weight(f, axis)) == v {
                        b.push((r, s, f));
                    }
                }
            }
        }
        let n = b.len();
        let mut rows = M::<(u32, T), Vec<i64>>::new();
        for (i, &t) in b.iter().enumerate() {
            let u = U::from([(t, 1)]);
            for j in 0..5 {
                for (z, x) in if j == 4 { shift(&u, 12) } else { raise(&u, j) } {
                    rows.entry((j, z)).or_insert(vec![0; n])[i] = x;
                }
            }
        }
        let mut piv = M::<usize, Vec<i64>>::new();
        for mut row in rows.into_values() {
            for i in 0..n {
                let c = row[i].rem_euclid(P);
                if c == 0 {
                    continue;
                }
                if let Some(y) = piv.get(&i) {
                    for k in i..n {
                        row[k] = (row[k] - y[k] * c) % P;
                    }
                } else {
                    let a = inv(c);
                    for x in &mut row {
                        *x = *x * a % P;
                    }
                    piv.insert(i, row);
                    break;
                }
            }
        }
        assert_eq!(piv.len() + 1, n);
        let free = (0..n).find(|i| !piv.contains_key(i)).unwrap();
        let mut sol = vec![0; n];
        sol[free] = 1;
        for (&i, r) in piv.iter().rev() {
            sol[i] = -r.iter().zip(&sol).map(|(x, y)| x * y).sum::<i64>() % P;
        }
        let u = (1..500)
            .map(|k| {
                b.iter()
                    .zip(&sol)
                    .filter_map(|(&t, x)| {
                        let y = (k * x + P / 2).rem_euclid(P) - P / 2;
                        (y != 0).then_some((t, y))
                    })
                    .collect::<U>()
            })
            .min_by_key(|y| y.values().map(|x| x.abs()).sum::<i64>())
            .unwrap();
        assert!(
            !u.is_empty() && shift(&u, 12).is_empty() && (0..4).all(|j| raise(&u, j).is_empty())
        );
        let mark = |q: &U| shift(&shift(&shift(q, 21), 12), 5);
        let out = mark(&flip(&u));
        assert!(mark(&u).is_empty() && !out.is_empty() && act(&out).is_empty());
        assert!((0..4).all(|j| raise(&out, j).is_empty()));
        let mut bad = u.clone();
        *bad.values_mut().next().unwrap() *= -1;
        assert!(!shift(&bad, 12).is_empty() || (0..4).any(|j| !raise(&bad, j).is_empty()));
        println!(
            "{v:?} n={n} u={u:?} out={} first={:?}",
            out.len(),
            out.first_key_value()
        );
    }
}
