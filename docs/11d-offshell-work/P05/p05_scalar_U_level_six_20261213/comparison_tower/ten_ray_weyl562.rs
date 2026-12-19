use std::collections::BTreeMap as M;
type W = [i32; 4];
const P: i64 = 998244353;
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

fn gam(m: u32, x: u32) -> (u32, i64) {
    let i = if x >= 8 { x - 8 } else { 7 - x };
    let c = if x >= 8 { 1 } else { sg(x & 10) };
    if (m >> i & 1 == 1) == (x >= 8) {
        return (m, 0);
    }
    (m ^ (1 << i), c * sgn(m, i))
}
fn hat(m: u32, x: u32) -> (u32, i64) {
    let (n, c) = gam(m, 15 - x);
    (n, c * sg(x & 10))
}
fn raise(x: u32, j: u32) -> (u32, i64) {
    let (c, d) = op(x, if j == 3 { 8 } else { j + 5 });
    let (z, e) = op(c, j);
    (z, d * e)
}
fn lift(m: u32, j: u32) -> M<u32, i64> {
    let mut row = M::new();
    for x in 0..16 {
        let (z, c) = raise(x, j);
        if c == 0 {
            continue;
        }
        let (n, b) = hat(m, x);
        let (r, e) = gam(n, z);
        *row.entry(r).or_insert(0) += c * b * e;
    }
    row.retain(|_, c| *c != 0);
    for x in row.values_mut() {
        assert_eq!(*x % 2, 0);
        *x /= 2;
    }
    row
}
fn main() {
    let mut weights = M::<W, Vec<(u32, u32)>>::new();
    for m in (0u32..256).rev() {
        let w = plus([0, 0, 0, -4], weight(m, |x| wt(x + 8)));
        for x in 0..16 {
            let (n, g) = gam(m, x);
            for j in 0..4 {
                let mut row = lift(n, j);
                for z in row.values_mut() {
                    *z *= g;
                }
                for (a, b) in lift(m, j) {
                    let (t, c) = gam(a, x);
                    *row.entry(t).or_default() -= b * c;
                }
                let (y, b) = raise(x, j);
                let (t, c) = gam(m, y);
                *row.entry(t).or_default() -= b * c;
                assert!(row.values().all(|&z| z == 0));
            }
        }
        for f in (0u32..512).rev() {
            if !matches!(f.count_ones(), 2 | 3) {
                continue;
            }
            let u = plus(w, weight(f, axis));
            if dom(u) {
                weights.entry(u).or_default().push((m, f));
            }
        }
    }
    println!("16384 commutators checked");
    let mut total = 0i128;
    let mut check = 0i128;
    for (w, b) in weights {
        let n = b.len();
        let mut rows = M::<(u32, u32, u32), Vec<i64>>::new();
        for (i, &(m, f)) in b.iter().enumerate() {
            for j in 0..4 {
                for (t, k) in lift(m, j) {
                    rows.entry((j, t, f)).or_insert_with(|| vec![0; n])[i] += k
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
                    rows.entry((j, m, h | (1 << z)))
                        .or_insert_with(|| vec![0; n])[i] += sgn(f, a) * sgn(h, z) * d;
                }
            }
        }
        let mut p = M::new();
        for row in rows.into_values() {
            compress(&mut p, row)
        }
        let mut a = 1i128;
        let mut bden = 1i128;
        for i in 0..4 {
            let v = 7 - 2 * i as i128;
            let y = v + w[i] as i128;
            a *= y;
            bden *= v;
            for j in 0..i {
                let u = 7 - 2 * j as i128;
                let z = u + w[j] as i128;
                a *= z * z - y * y;
                bden *= u * u - v * v;
            }
        }
        assert_eq!(a % bden, 0);
        check += a / bden * (n - p.len()) as i128;
        if p.len() == n {
            continue;
        }
        let mut dims = vec![n - p.len()];
        for d in 1..=3 {
            let mut rows = M::new();
            for (i, &(m, f)) in b.iter().enumerate() {
                let l = f.count_ones();
                let h = if l == 2 {
                    [18, -90, -4][d as usize - 1]
                } else {
                    -1
                };
                for a in 0..8u32 {
                    if f >> (a ^ 4) & 1 == 0 {
                        continue;
                    }
                    for c in 0..8u32 {
                        if a % 4 == c % 4 || d > 1 && f >> (c ^ 4) & 1 == 0 {
                            continue;
                        }
                        for e in 0..8u32 {
                            if e % 4 == a % 4 || e % 4 == c % 4 {
                                continue;
                            }
                            for x in 0..16 {
                                let (u, r) = hat(m, x);
                                for y in 0..x {
                                    let val = h * test(d, a, c, e, f, x, y);
                                    if val == 0 {
                                        continue;
                                    }
                                    let (v, k) = hat(u, y);
                                    let (u2, r2) = hat(m, y);
                                    let (v2, k2) = hat(u2, x);
                                    assert!(v == v2 || k * r == 0 || k2 * r2 == 0);
                                    let z = if k * r != 0 { v } else { v2 };
                                    let coeff = val * (r * k - r2 * k2);
                                    if coeff != 0 {
                                        rows.entry((a, c, e, z)).or_insert_with(|| vec![0; n])
                                            [i] += coeff;
                                    }
                                }
                            }
                            if d < 3 {
                                break;
                            }
                        }
                        if d == 1 {
                            break;
                        }
                    }
                }
            }
            for row in rows.into_values() {
                compress(&mut p, row)
            }
            dims.push(n - p.len());
        }
        total += a / bden * (n - p.len()) as i128;
        println!("wt {w:?} n {n} dims {dims:?}");
    }
    println!("before {check} after {total}");
    assert_eq!(check, 256 * 120);
    assert_eq!(total, 4096);
}
