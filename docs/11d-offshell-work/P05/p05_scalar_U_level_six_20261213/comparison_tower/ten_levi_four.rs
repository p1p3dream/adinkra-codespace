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
fn main() {
    let mut rel = M::<W, Vec<Vec<((u32, u32), i64)>>>::new();
    let j = 4;
    let forms: Vec<_> = (0..512u32).filter(|x| x.count_ones() == j).collect();
    for i in 0..9u32 {
        for a in 0..16 {
            let mut row = vec![];
            let w = plus(axis(i), wt(a));
            for m in (0..512u32).filter(|m| m.count_ones() == 3 && m >> i & 1 == 0) {
                let mut z = M::new();
                let mate = |n: u32| if n == 8 { 8 } else { n ^ 4 };
                let f = |n: u32| if n == 8 { 1 } else { 2 };
                for u in (0..9).filter(|h| m >> h & 1 != 0) {
                    let mm = m ^ (1 << u);
                    for v in (0..9).filter(|h| mm >> h & 1 != 0) {
                        let l = (mm ^ (1 << v)).trailing_zeros();
                        let (b, d) = op(a, mate(l));
                        let (c, e) = op(b, mate(v));
                        let (r, p) = op(c, mate(u));
                        *z.entry(r).or_insert(0) +=
                            d * e * p * sgn(m, u) * sgn(mm, v) * f(u) * f(v) * f(l);
                    }
                }
                for (c, x) in z {
                    if x == 0 {
                        continue;
                    }
                    let form = (1 << i) | m;
                    assert_eq!(plus(wt(c), weight(form, axis)), w);
                    row.push(((c, form), sgn(form, i) * x));
                }
            }
            rel.entry(w).or_default().push(row);
        }
    }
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
                let c = inv(x);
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
    for v in [[3, 1, 1, 1], [3, 3, 3, 3]] {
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
            for (h, mut block) in blocks {
                let w = plus(plus(v, axis(axis_id as u32)), weight(h, wt).map(|x| -x));
                for &(i, f) in block.keys() {
                    assert_eq!(plus(wt(i), weight(f, axis)), w)
                }
                if let Some(rr) = rel.get(&w) {
                    for r in rr {
                        for &(ix, x) in r {
                            *block.entry(ix).or_default().entry(n).or_default() += x;
                        }
                        n += 1;
                    }
                }
                for row in block.into_values() {
                    push(row);
                }
            }
            println!("axis {axis_id}: cols {n} residual {}", n - push(M::new()));
        }
    }
    println!("combined {rank}/{n} visits {visits}");
}
