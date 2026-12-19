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

fn cliff(x: u32, m: u32) -> (u32, i64) {
    let i = if x < 8 { 7 - x } else { x - 8 };
    let bit = 1 << i;
    let w = if (x < 8) == (m & bit != 0) {
        sgn(m, i) * if x < 8 { 2 * sg(x & 10) } else { 1 }
    } else {
        0
    };
    (m ^ bit, w)
}

fn mw(m: u32) -> W {
    let mut w = weight(m, |j| wt(j + 8));
    w[3] -= 4;
    w
}
fn main() {
    let mut blocks = M::<W, Vec<(u32, u32)>>::new();
    for m in 0..256 {
        for f in 0u32..512 {
            if f.count_ones() != 3 {
                continue;
            }
            let w = plus(mw(m), weight(f, axis));
            if dom(w) {
                blocks.entry(w).or_default().push((m, f));
            }
        }
    }
    for roots in [&[0, 21][..], &[0, 5, 21], &[0, 12, 21]] {
        let mut tot = (0, 0);
        for (&w, cols) in &blocks {
            let mut piv = M::<_, Vec<((u32, u32, u32), i64)>>::new();
            for &(m, f) in cols {
                let mut col = M::new();
                for x in 0..16 {
                    let (n, c) = cliff(x, m);
                    if c == 0 {
                        continue;
                    }
                    let r = Row::from([((15 - x, f), c * sg(x & 10))]);
                    for ((b, g), v) in residual(&r, roots) {
                        assert_eq!(w, plus(mw(n), plus(wt(b), weight(g, axis))));
                        col.insert((n, b, g), v % P);
                    }
                }
                while let Some((&k, &v)) = col.first_key_value() {
                    if v == 0 {
                        col.remove(&k);
                        continue;
                    }
                    if let Some(p) = piv.get(&k) {
                        for &(a, b) in p {
                            let t = col.entry(a).or_default();
                            *t = (*t - b * v) % P;
                        }
                    } else {
                        let i = inv(v);
                        piv.insert(
                            k,
                            col.into_iter()
                                .filter(|x| x.1 != 0)
                                .map(|(a, b)| (a, b * i % P))
                                .collect(),
                        );
                        break;
                    }
                }
            }
            println!("{w:?} {}/{}", piv.len(), cols.len());
            tot.0 += piv.len();
            tot.1 += cols.len();
        }
        println!("kept roots {roots:?} rank {tot:?}");
    }
}
