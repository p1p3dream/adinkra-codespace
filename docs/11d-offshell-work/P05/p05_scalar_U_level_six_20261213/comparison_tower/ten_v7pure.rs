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
fn main() {
    let s = hw(7, [1, 1, 1, 1]);
    let a = hw(13, [3, 1, 1, 1]);
    let mut pure = M::<u32, i64>::new();
    for (&m, &x) in &a {
        for (&g, &y) in &s {
            if g & m == g {
                *pure.entry(m ^ g).or_default() += x * y * sh(g, m ^ g);
            }
        }
    }
    pure.retain(|_, x| *x != 0);
    println!(
        "A7 S {} terms, deletion {} {:?}",
        s.len(),
        pure.len(),
        pure.first_key_value()
    );
    assert!(!pure.is_empty());
    for k in [7u32] {
        for v in [[3, 1, 1, 1], [3, 3, 3, 3]] {
            let b: Vec<_> = (0..65536u32)
                .filter(|m| m.count_ones() == k)
                .flat_map(|m| {
                    (0..9)
                        .filter_map(move |f| (plus(weight(m, wt), axis(f)) == v).then_some((m, f)))
                })
                .collect();
            let mut rows = M::<(u32, u32, u32), M<usize, i64>>::new();
            let mut test = M::<u32, M<usize, i64>>::new();
            for (i, &(m, f)) in b.iter().enumerate() {
                for j in 0..4 {
                    let h = if j == 3 { 8 } else { j + 5 };
                    if f == j + 4 {
                        rows.entry((j, m, h)).or_default().insert(i, -1);
                    }
                    if f == if j == 3 { 8 } else { j + 1 } {
                        rows.entry((j, m, j))
                            .or_default()
                            .insert(i, if j == 3 { 2 } else { 1 });
                    }
                    for r in 0..16 {
                        if m >> r & 1 == 0 {
                            continue;
                        }
                        let (l, x) = op(r, h);
                        let (t, y) = op(l, j);
                        if x * y != 0 && m >> t & 1 == 0 {
                            *rows
                                .entry((j, m ^ (1 << r) ^ (1 << t), f))
                                .or_default()
                                .entry(i)
                                .or_default() += x * y * sgn(m, r) * sgn(m ^ (1 << r), t);
                        }
                    }
                }
                for r in 0..16 {
                    if m >> r & 1 != 0 {
                        let (l, x) = op(r, f);
                        if l == 15 && x != 0 {
                            test.entry(m ^ (1 << r))
                                .or_default()
                                .insert(i, x * sgn(m, r));
                        }
                    }
                }
            }
            let mut q = M::new();
            let mut visits = 0;
            for r in rows.values() {
                push(&mut q, &mut visits, r.clone());
            }
            println!(
                "head {v:?} n {} highest null {} visits {visits}",
                b.len(),
                b.len() - q.len()
            );
            if v[1] == 1 {
                for (&m, &x) in &pure {
                    test.entry(m).or_default().insert(b.len(), x);
                }
            }
            for r in test.values() {
                push(&mut q, &mut visits, r.clone());
            }
            println!(
                "joint residual {} visits {visits}",
                b.len() + usize::from(v[1] == 1) - q.len()
            );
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
