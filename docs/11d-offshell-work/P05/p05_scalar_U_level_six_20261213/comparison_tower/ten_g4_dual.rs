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
fn high(b: &Row) -> bool {
    let mut rows = M::<(u32, u32, u32), M<usize, i64>>::new();
    for (&(m, f), &x) in b {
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
                    .entry(0)
                    .or_default() += x * sgn(m, a) * sgn(h, z) * d * e;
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
                    .entry(0)
                    .or_default() += x * sgn(f, a) * sgn(h, z) * d;
            }
        }
    }
    rows.values().all(|r| r.values().all(|&x| x == 0))
}
fn main() {
    let terms: Vec<_> = (0u32..65536)
        .filter(|m| m.count_ones() == 3 && weight(*m, wt) == [3, 1, 1, 1])
        .collect();
    assert_eq!(terms.len(), 4);
    let mut omega = Row::new();
    for n in 0..625 {
        let mut a = n;
        let z: Row = terms
            .iter()
            .map(|&m| {
                let x = a % 5 - 2;
                a /= 5;
                ((m, 0), x)
            })
            .collect();
        if z.values().any(|&x| x == 1) && high(&z) {
            omega = z;
            break;
        }
    }
    println!("omega {omega:?}");
    assert!(!omega.is_empty());
    let mut out = Row::new();
    for f in (0u32..512).filter(|x| x.count_ones() == 3) {
        let mut g = 0;
        let mut factor = 1;
        for j in (0..9).rev() {
            if f >> j & 1 != 0 {
                let q = if j == 8 { 8 } else { j ^ 4 };
                factor *= sgn(g, q) * if j == 8 { 1 } else { 2 };
                g |= 1 << q;
            }
        }
        for r in 0..16 {
            let (u, d) = blade(r, g);
            let s = 15 - u;
            if d == 0 || r >= s {
                continue;
            }
            for (&(h, _), &x) in &omega {
                let mut y = x * d * sg(u & 10) * factor;
                let mut m = 65535 ^ (1 << r) ^ (1 << s);
                y *= sgn(65535, r) * sgn(65535 ^ (1 << r), s);
                for a in 0..16 {
                    if h >> a & 1 == 1 {
                        let i = 15 - a;
                        if m >> i & 1 == 0 {
                            y = 0;
                            break;
                        }
                        y *= sg(a & 10) * sgn(m, i);
                        m ^= 1 << i;
                    }
                }
                if y != 0 {
                    *out.entry((m, f)).or_default() += y;
                }
            }
        }
    }
    out.retain(|_, x| *x != 0);
    println!("terms {} first {:?}", out.len(), out.first_key_value());
    assert!(!out.is_empty() && high(&out));
    let mut f23 = M::<u32, Row>::new();
    let mut d3 = M::<u32, Row>::new();
    for (&(m, f), &x) in &out {
        assert_eq!(plus(weight(m, wt), weight(f, axis)), [3, 1, 1, 1]);
        for a in 0..16 {
            if m >> a & 1 == 1 {
                *d3.entry(m ^ (1 << a))
                    .or_default()
                    .entry((a, f))
                    .or_default() += sgn(m, a) * x;
            } else {
                let (q, y) = op(15 - a, 0);
                if y != 0 {
                    *f23.entry(m ^ (1 << a))
                        .or_default()
                        .entry((q, f))
                        .or_default() += sgn(m, a) * x * sg(a & 10) * y;
                }
            }
        }
    }
    for (b, r) in [(&f23, vec![21, 12]), (&d3, vec![12, 5])] {
        let fails = b.values().filter(|x| !residual(x, &r).is_empty()).count();
        println!("roots {r:?} masks {} failed {fails}", b.len());
        assert_eq!(fails, 0);
        for k in 0..2 {
            assert!(b.values().any(|x| !residual(x, &r[k..k + 1]).is_empty()));
        }
    }
    let mut y = M::<(u32, u32, u32), i64>::new();
    for (&(m, f), &x) in &out {
        if f >= 256 {
            continue;
        }
        let mut a = vec![];
        let mut d = x;
        for j in 0..8 {
            if f >> j & 1 == 1 {
                let b = j ^ 4;
                for &c in &a {
                    if c > b {
                        d = -d;
                    }
                }
                a.push(b)
            }
        }
        let q = a.iter().fold(0u32, |m, &i| m | (1 << i));
        if q & (q >> 4) != 0 {
            continue;
        }
        for b in 0..8 {
            if (q | (q >> 4)) >> (b % 4) & 1 == 1 {
                continue;
            }
            for &v in &a {
                for r in 0..16 {
                    if m >> r & 1 == 0 {
                        continue;
                    }
                    let (t, j) = op(r, b);
                    let (l, k) = op(t, v);
                    let p = 15 - l;
                    if p <= r || m >> p & 1 == 0 {
                        continue;
                    }
                    *y.entry((q | 1 << b, v, m ^ (1 << r) ^ (1 << p)))
                        .or_default() +=
                        d * j * k * sgn(q, b) * sg(l & 10) * sgn(m, r) * sgn(m ^ (1 << r), p);
                }
            }
        }
    }
    y.retain(|_, x| *x != 0);
    println!("H4 {} first {:?}", y.len(), y.first_key_value());
    assert!(!y.is_empty());
    let mut g4 = M::<(u32, u32), i64>::new();
    for (&(m, f), &x) in &out {
        for r in 0..16 {
            if m >> r & 1 == 0 {
                continue;
            }
            for a in 0..9 {
                if f >> a & 1 != 0 {
                    continue;
                }
                for b in a + 1..9 {
                    if f >> b & 1 != 0 {
                        continue;
                    }
                    let u = if a == 8 { 8 } else { a ^ 4 };
                    let v = if b == 8 { 8 } else { b ^ 4 };
                    let (q, c) = op(r, v);
                    let (t, d) = op(q, u);
                    let p = 15 - t;
                    if p <= r || m >> p & 1 == 0 {
                        continue;
                    }
                    let mut coef = 2 * c * d;
                    if u == b {
                        coef -= 1;
                    }
                    *g4.entry((f | 1 << a | 1 << b, m ^ (1 << r) ^ (1 << p)))
                        .or_default() += x
                        * coef
                        * sg(t & 10)
                        * sgn(m, r)
                        * sgn(m ^ (1 << r), p)
                        * sgn(f, a)
                        * sgn(f, b)
                        * if b == 8 { 1 } else { 2 };
                }
            }
        }
    }
    g4.retain(|(m, _), x| *x != 0 && m.count_ones() == 5 && *m == 271);
    println!("G4 first {:?}", g4.first_key_value());
}
