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

fn ins(u: &Row) -> Row {
    let mut t = Row::new();
    for (&(s, f), &c) in u {
        for j in 0..9 {
            if f >> j & 1 != 0 {
                continue;
            }
            let (a, d) = op(s, if j == 8 { 8 } else { j ^ 4 });
            *t.entry((a, f | 1 << j)).or_default() +=
                c * d * sgn(f, j) * if j == 8 { 1 } else { 2 };
        }
    }
    t.retain(|_, x| *x != 0);
    t
}
type A = M<u32, i64>;
fn blade(f: u32) -> A {
    let mut a = A::new();
    let i = f.trailing_zeros();
    let j = 31 - f.leading_zeros();
    assert_eq!(f.count_ones(), 2);
    for q in 0..16 {
        let (r, d) = op(q, j);
        let (t, e) = op(r, i);
        let (b, h) = op(q, i);
        let (y, g) = op(b, j);
        if d * e == 0 && g * h == 0 {
            continue;
        }
        if d * e * g * h != 0 {
            assert_eq!(t, y)
        }
        let v = if d * e != 0 { t } else { y };
        if v < 15 - q {
            a.insert((1 << v) | (1 << (15 - q)), (d * e - g * h) * sg(q & 10));
        }
    }
    a
}
fn four(f: u32) -> A {
    let mut a = A::new();
    let i = f.trailing_zeros();
    for j in i + 1..9 {
        if f >> j & 1 == 0 {
            continue;
        }
        let x = 1 << i | 1 << j;
        for (u, c) in blade(x) {
            for (v, d) in blade(f ^ x) {
                if u & v == 0 {
                    *a.entry(u | v).or_default() += -sgn(f, j) * c * d * sh(u, v);
                }
            }
        }
    }
    a.retain(|_, x| *x != 0);
    a
}
fn sh(a: u32, b: u32) -> i64 {
    (0..16)
        .filter(|i| a >> i & 1 != 0)
        .map(|i| sgn(b, i))
        .product()
}
fn tri(f: u32) -> A {
    assert_eq!(f.count_ones(), 3);
    let mut r = A::new();
    for q in 0..16 {
        for j in 0..9 {
            if f >> j & 1 == 0 {
                continue;
            }
            let g = f ^ (1 << j);
            let i = g.trailing_zeros();
            let k = 31 - g.leading_zeros();
            for (u, v, eps) in [(i, k, 1), (k, i, -1)] {
                let (a, x) = op(q, v);
                let (b, y) = op(a, u);
                let (c, z) = op(b, j);
                if c < 15 - q && x * y * z != 0 {
                    *r.entry(1 << c | 1 << (15 - q)).or_default() +=
                        sgn(f, j) * eps * x * y * z * sg(q & 10);
                }
            }
        }
    }
    r
}
fn main() {
    let w = ins(&Row::from([((15, 1), 1)]));
    let v = ins(&w);
    let u = ins(&v);
    assert_eq!(lc(&v), v.iter().map(|(&k, &x)| (k, 12 * x)).collect());
    assert_eq!(lc(&u), u.iter().map(|(&k, &x)| (k, 15 * x)).collect());
    println!("V2 {v:?} {u:?}");
    for j in 0..9 {
        let mut out = A::new();
        let mut dual = A::new();
        for (&(s, f), &x) in &u {
            let (a, d) = op(s, j);
            if d == 0 {
                continue;
            }
            for (k, y) in four(f) {
                let b = 15 - a;
                if k >> b & 1 == 1 {
                    *out.entry(k ^ 1 << b).or_default() += x * d * y * sg(a & 10) * sgn(k, b);
                }
            }
        }
        for (&(s, f), &x) in &v {
            let i = if j == 8 { 8 } else { j ^ 4 };
            if f >> i & 1 == 0 {
                continue;
            }
            for (k, y) in blade(f ^ 1 << i) {
                if k >> s & 1 == 0 {
                    *dual.entry(k | 1 << s).or_default() +=
                        x * y * sgn(k, s) * sgn(f, i) * if j == 8 { 2 } else { 1 };
                }
            }
        }
        out.retain(|_, x| *x != 0);
        dual.retain(|_, x| *x != 0);
        let mut r = A::new();
        for (&(s, f), &v) in &Row::from([((15, 1), 1)]) {
            if f >> j & 1 != 0 {
                continue;
            }
            for (k, c) in blade(f | 1 << j) {
                if k >> s & 1 != 0 {
                    continue;
                }
                *r.entry(k | 1 << s).or_default() += v * sgn(f, j) * sgn(k, s) * c;
            }
        }
        r.retain(|_, x| *x != 0);
        for k in out
            .keys()
            .chain(dual.keys())
            .chain(r.keys())
            .collect::<std::collections::BTreeSet<_>>()
        {
            println!(
                "{j} {k} {} {} {}",
                out.get(k).unwrap_or(&0),
                r.get(k).unwrap_or(&0),
                dual.get(k).unwrap_or(&0)
            )
        }
    }
}
