use std::collections::BTreeMap as M;
type W = [i32; 4];
const P: i64 = 1009;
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

fn orbit(w: W) -> i64 {
    let mut d = 1;
    for i in 0..4 {
        d *= if w[i] == 0 { 1 } else { 2 };
    }
    let mut g = 1;
    for i in 0..4 {
        g *= 1 + (0..i).filter(|&j| w[j] == w[i]).count() as i64;
    }
    d * 24 / g
}
fn main() {
    let mut weights = M::new();
    for f in 0u32..512 {
        if f.count_ones() != 4 {
            continue;
        }
        let u = weight(f, axis);
        for i in 0..16 {
            for j in i + 1..16 {
                let w = plus(u, plus(wt(i), wt(j)));
                if dom(w) {
                    weights.entry(w).or_insert_with(Vec::new).push((i, j, f));
                }
            }
        }
    }
    let mut cache = M::new();
    for roots in [
        &[24, 15, 8][..],
        &[24, 15, 3][..],
        &[24, 8, 3][..],
        &[24, 8, 0][..],
        &[24, 3, 0][..],
        &[15, 8, 3][..],
        &[15, 8, 0][..],
        &[15, 3, 0][..],
        &[8, 3, 0][..],
    ] {
        let (mut total, mut allowed) = (0, 0);
        for (&w, b) in &weights {
            let n = b.len();
            let mut rows = M::new();
            for (k, &(i, j, f)) in b.iter().enumerate() {
                for (s, t, d) in [(i, j, 1), (j, i, -1)] {
                    let h = cache
                        .entry((roots, s, f))
                        .or_insert_with(|| residual(&Row::from([((s, f), 1)]), roots));
                    for (&(a, g), &v) in h.iter() {
                        rows.entry((t, a, g)).or_insert_with(|| vec![0; n])[k] = d * v;
                    }
                }
            }
            let mut piv = M::<usize, Vec<i64>>::new();
            for mut row in rows.into_values() {
                for c in &mut row {
                    *c %= P
                }
                for j in 0..n {
                    if row[j] == 0 {
                        continue;
                    }
                    let x = row[j];
                    if let Some(p) = piv.get(&j) {
                        for k in j..n {
                            row[k] = (row[k] - x * p[k]) % P
                        }
                    } else {
                        for a in &mut row {
                            *a = *a * inv(x) % P;
                        }
                        piv.insert(j, row);
                        break;
                    }
                }
            }
            let free = n - piv.len();
            let size = orbit(w);
            total += n as i64 * size;
            allowed += free as i64 * size;
            if free > 0 {
                println!("weight {w:?} cols {n} remain {free} orbit {size}");
            }
        }
        assert_eq!(total, 120 * 126);
        println!("roots {roots:?} total {total} upper {allowed}");
    }
}
