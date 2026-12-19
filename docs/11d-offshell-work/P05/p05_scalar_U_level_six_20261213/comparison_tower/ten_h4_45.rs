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
fn solve(j: u32) {
    let forms: Vec<_> = (0u32..512).filter(|m| m.count_ones() == 3).collect();
    let mut rank = 0;
    let mut piv = M::<usize, M<usize, i64>>::new();
    let mut visits = 0;
    let mut push = |row: M<usize, i64>| {
        let mut row = row;
        while let Some((&i, &x)) = row.first_key_value() {
            if x % P == 0 {
                row.remove(&i);
                continue;
            }
            if let Some(r) = piv.get(&i) {
                visits += r.len();
                assert!(visits <= 200000000);
                for (&j, &y) in r {
                    let v = row.entry(j).or_default();
                    *v = (*v - (x % P) * y) % P;
                }
            } else {
                let c = inv(x % P);
                for v in row.values_mut() {
                    *v = (*v % P) * c % P
                }
                piv.insert(i, row);
                rank += 1;
                break;
            }
        }
        rank
    };
    let mut n = 0usize;
    for v in [[3, 1, 1, 1]] {
        let mut b = vec![];
        for m in 0u32..65536 {
            if m.count_ones() != 11 {
                continue;
            }
            let w = weight(m, wt);
            for &f in &forms {
                if plus(w, weight(f, axis)) == v {
                    b.push((m, f));
                }
            }
        }
        let off = n;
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
        for row in rows.into_values() {
            push(row);
        }
        println!(
            "weight {v:?} cols {} highest null {}",
            b.len(),
            n - push(M::new())
        );
        let mut out = M::<(u32, u32, u32), M<usize, i64>>::new();
        for (i, &(m, f)) in b.iter().enumerate() {
            for x in 0u32..16 {
                let a = [0, 1, 2, 3].map(|i| i + 4 * ((x >> i) & 1));
                let vol = a.iter().fold(0u32, |s, i| s | (1 << i));
                let dual = (f >> 4) | ((f & 15) << 4);
                if f >= 256 || dual & vol != dual {
                    continue;
                }
                let y = (vol ^ dual).trailing_zeros();
                for v in a {
                    if v == y {
                        continue;
                    }
                    let mut e = sgn(dual, y);
                    for b in 0..9 {
                        for c in b + 1..9 {
                            if (f >> b & 1) == 1 && (f >> c & 1) == 1 && (b ^ 4) > (c ^ 4) {
                                e = -e
                            }
                        }
                    }
                    let z = (1 << y) | (1 << v);
                    if v > y {
                        e = -e;
                    }
                    for r in 0..16 {
                        if m >> r & 1 == 0 {
                            continue;
                        }
                        let (a, c) = blade(r, z);
                        let p = 15 - a;
                        if c == 0 || m >> p & 1 == 0 {
                            continue;
                        }
                        assert_ne!(p, r);
                        if r > p {
                            continue;
                        }
                        let (xx, yy) = blade(p, z);
                        assert_eq!((xx, yy * sg(xx & 10)), (15 - r, -c * sg(a & 10)));
                        let n = m ^ (1 << r) ^ (1 << p);
                        *out.entry((v, x, n))
                            .or_default()
                            .entry(off + i)
                            .or_default() += e * c * sg(a & 10) * sgn(m, r) * sgn(m ^ (1 << r), p);
                    }
                }
            }
        }
        for row in out.into_values() {
            push(row);
        }
        println!("H{j} {v:?} residual {}", n - push(M::new()));
        for axis_id in 0..4 {
            if v[axis_id] != 3 {
                continue;
            }
            let mut blocks = M::<u32, M<(u32, u32), M<usize, i64>>>::new();
            for (i, &(m, f)) in b.iter().enumerate() {
                for r in 0..16 {
                    if r >> axis_id & 1 == 0 || m >> r & 1 == 1 {
                        continue;
                    }
                    let (a, d) = op(15 - r, axis_id as u32);
                    assert_ne!(d, 0);
                    *blocks
                        .entry(m | (1 << r))
                        .or_default()
                        .entry((a, f))
                        .or_default()
                        .entry(off + i)
                        .or_default() += d * sg(r & 10) * sgn(m, r);
                }
            }

            for (h, block) in blocks {
                if h > 24576 {
                    break;
                }
                if push(M::new()) == n {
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
                    for (ix, x) in residual(&r, &[21, 12]) {
                        *out.entry(ix).or_default().entry(col).or_default() += x;
                    }
                }
                for row in out.into_values() {
                    if push(row) == n {
                        println!("first full at {h}");
                        break;
                    }
                }
            }
            println!("axis {axis_id}: cols {n} residual {}", n - push(M::new()));
        }
    }
    println!("H{j} {rank}/{n} visits {visits}");
}
fn blade(mut a: u32, z: u32) -> (u32, i64) {
    let mut d = 1;
    for i in 0..4 {
        if z >> i & 17 == 17 {
            let k = z & !(17 << i);
            let (b, c) = blade(a, k);
            return (
                b,
                2 * c * sgn(k, i) * sgn(k, i + 4) * if b >> i & 1 == 1 { 1 } else { -1 },
            );
        }
    }
    for i in (0..9).rev() {
        if z >> i & 1 != 0 {
            let (b, c) = op(a, i);
            a = b;
            d *= 2 * c;
        }
    }
    (a, d / 2)
}
fn main() {
    solve(4)
}
