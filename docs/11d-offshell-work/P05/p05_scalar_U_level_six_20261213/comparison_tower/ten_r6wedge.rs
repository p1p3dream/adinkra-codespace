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
fn hw(k: u32, w: W) -> M<u32, i64> {
    let b: Vec<u32> = (0..65536u32)
        .filter(|&m| m.count_ones() == k && weight(m, wt) == w)
        .collect();
    let mut rows = M::<_, M<usize, i64>>::new();
    for (i, &m) in b.iter().enumerate() {
        for j in 0..4 {
            for a in 0..16 {
                if m >> a & 1 == 0 {
                    continue;
                }
                let (u, d) = op(a, if j == 3 { 8 } else { 5 + j });
                let (v, e) = op(u, j);
                if d * e == 0 || m >> v & 1 != 0 {
                    continue;
                }
                let n = m ^ (1 << a);
                *rows
                    .entry((j, n | (1 << v)))
                    .or_default()
                    .entry(i)
                    .or_default() += d * e * sgn(m, a) * sgn(n, v);
            }
        }
    }
    let mut piv = M::new();
    let mut visits = 0;
    for r in rows.values() {
        push(&mut piv, &mut visits, r.clone());
    }
    assert_eq!(piv.len() + 1, b.len());
    let mut a = vec![0; b.len()];
    a[(0..b.len()).find(|i| !piv.contains_key(i)).unwrap()] = 1;
    for (&i, r) in piv.iter().rev() {
        let t = -r.iter().map(|(&j, &x)| a[j] * x).sum::<i64>();
        a[i] = (t + P / 2).rem_euclid(P) - P / 2;
    }
    let a = (1..=256)
        .find_map(|d| {
            let u: Vec<i64> = a
                .iter()
                .map(|t| (t * d + P / 2).rem_euclid(P) - P / 2)
                .collect();
            (u.iter().all(|x| x.abs() < 256)
                && rows
                    .values()
                    .all(|r| r.iter().map(|(&j, &x)| u[j] * x).sum::<i64>() == 0))
            .then_some(u)
        })
        .unwrap();
    for r in rows.values() {
        assert_eq!(r.iter().map(|(&j, &x)| a[j] * x).sum::<i64>(), 0);
    }
    b.into_iter().zip(a).filter(|x| x.1 != 0).collect()
}
fn sh(a: u32, b: u32) -> i64 {
    (0..16)
        .filter(|i| a >> i & 1 != 0)
        .map(|i| sgn(b, i))
        .product()
}
type Row = M<(u32, u32), i64>;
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
fn blade(f: u32, s: u32) -> A {
    if f == 0 {
        return A::from([(s, 1)]);
    }
    let mut a = A::new();
    for j in 0..9 {
        if f >> j & 1 != 0 {
            for (t, c) in blade(f ^ (1 << j), s) {
                let (u, d) = op(t, j);
                *a.entry(u).or_default() += c * d * sgn(f, j);
            }
        }
    }
    a.retain(|_, v| *v != 0);
    a
}
fn del(a: &A, s: u32) -> A {
    let j = 15 - s;
    a.iter()
        .filter(|&(&m, _)| m >> j & 1 != 0)
        .map(|(&m, &c)| (m ^ (1 << j), c * sg(s & 10) * sgn(m, j)))
        .collect()
}
fn main() {
    let omega = hw(8, [0; 4]);
    let top = hw(13, [3, 1, 1, 1]);
    println!("invariant {}", omega.len());
    let mut r = ins(&Row::from([((15, 0), 1)]));
    for k in [2, 3] {
        r = ins(&r);
        let mut six = M::<u32, A>::new();
        for f in 0..512u32 {
            if f.count_ones() != k {
                continue;
            }
            let mut a = A::new();
            for s in 0..16 {
                for (t, c) in blade(f, s) {
                    for (m, x) in del(&del(&omega, 15 - s), t) {
                        *a.entry(m).or_default() += sg(s & 10) * c * x;
                    }
                }
            }
            a.retain(|_, v| *v != 0);
            assert!(!a.is_empty());
            six.insert(f, a);
        }
        let h = &six[&((1 << k) - 1)];
        let mut v = [2, 2, 0, 0];
        if k == 3 {
            v[2] = 2;
        }
        let y = hw(6, v);
        let (i, &p) = h.first_key_value().unwrap();
        assert_eq!(h.len(), y.len());
        for (m, x) in h {
            assert_eq!(x * y[i], p * y[m]);
        }
        let mut pure = A::new();
        for (&m, &c) in &top {
            for (&n, &d) in h {
                if m & n == n {
                    *pure.entry(m ^ n).or_default() += c * d * sh(n, m ^ n);
                }
            }
        }
        pure.retain(|_, v| *v != 0);
        assert!(!pure.is_empty());
        let mut wedge = A::new();
        for (&(s, f), &x) in &r {
            for (&m, &c) in &six[&f] {
                if m >> s & 1 == 0 {
                    *wedge.entry(m ^ (1 << s)).or_default() += x * c * sgn(m, s);
                }
            }
        }
        wedge.retain(|_, v| *v != 0);
        println!("G{k} S wedge {} {:?}", wedge.len(), wedge.first_key_value());
        let spin = hw(7, [1; 4]);
        assert_eq!(spin.len(), wedge.len());
        let (i, &p) = wedge.first_key_value().unwrap();
        for (m, x) in &wedge {
            assert_eq!(x * spin[i], p * spin[m]);
        }
        let mut out = A::new();
        for (&(s, f), &x) in &r {
            let (a, d) = op(s, 0);
            for (m, c) in del(&six[&f], a) {
                *out.entry(m).or_default() += x * d * c;
            }
        }
        out.retain(|_, v| *v != 0);
        println!(
            "G{k} D6 {:?} E0 {:?} terms {}",
            pure.first_key_value(),
            out.first_key_value(),
            out.len()
        );
        let z = hw(5, [3, 1, 1, 1]);
        for (m, x) in &out {
            let (i, &p) = out.first_key_value().unwrap();
            assert_eq!(x * z[i], p * z[m]);
        }
    }
}
fn push(piv: &mut M<usize, M<usize, i64>>, visits: &mut usize, mut row: M<usize, i64>) {
    while let Some((&i, &x)) = row.first_key_value() {
        if x % P == 0 {
            row.remove(&i);
            continue;
        }
        if let Some(r) = piv.get(&i) {
            *visits += r.len();
            assert!(*visits < 200000000);
            for (&k, &y) in r {
                let z = row.entry(k).or_default();
                *z = (*z - x % P * y) % P
            }
        } else {
            let t = inv(x);
            for x in row.values_mut() {
                *x = *x % P * t % P
            }
            piv.insert(i, row);
            break;
        }
    }
}
