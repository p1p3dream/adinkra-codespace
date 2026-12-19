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
    let six = hw(6, [2, 2, 0, 0]);
    let two = hw(2, [2, 2, 0, 0]);
    let top = hw(13, [3, 1, 1, 1]);
    println!("six {},top {:?},two {:?}", six.len(), top, two);
    let mut pure = M::<u32, i64>::new();
    for (&m, &c) in &top {
        for (&n, &d) in &six {
            if m & n == n {
                *pure.entry(m ^ n).or_default() += c * d * sh(n, m ^ n)
            }
        }
    }
    pure.retain(|_, x| *x != 0);
    println!("pure {} {:?}", pure.len(), pure.first_key_value());
    assert!(!pure.is_empty());
    for k in [8] {
        for v in [[3, 1, 1, 1], [3, 3, 3, 3]] {
            let mut b = vec![];
            for m in 0u32..65536 {
                if m.count_ones() != k {
                    continue;
                }
                let w = weight(m, wt);
                for f in 0..16 {
                    if plus(w, wt(f)) == v {
                        b.push((m, f))
                    }
                }
            }
            let mut rows = M::<(u32, u32, u32), M<usize, i64>>::new();
            for (i, &(m, f)) in b.iter().enumerate() {
                for j in 0..4 {
                    for a in 0..=16 {
                        let x = if a == 16 {
                            f
                        } else {
                            if m >> a & 1 == 0 {
                                continue;
                            }
                            a
                        };
                        let (c, d) = op(x, if j == 3 { 8 } else { j + 5 });
                        let (z, e) = op(c, j);
                        if d * e == 0 {
                            continue;
                        }
                        let ix = if a == 16 {
                            (j, m, z)
                        } else {
                            if m >> z & 1 == 1 {
                                continue;
                            }
                            (j, m ^ (1 << a) ^ (1 << z), f)
                        };
                        *rows.entry(ix).or_default().entry(i).or_default() += d
                            * e
                            * if a == 16 {
                                1
                            } else {
                                sgn(m, a) * sgn(m ^ (1 << a), z)
                            };
                    }
                }
            }
            let raises = rows;
            let mut q = M::new();
            let mut visits = 0;
            for r in raises.values() {
                push(&mut q, &mut visits, r.clone())
            }
            println!("head {v:?} highest null {}", b.len() - q.len());

            let mut test = M::<u32, M<usize, i64>>::new();
            for (i, &(m, f)) in b.iter().enumerate() {
                for a in 0..16 {
                    if f == a || m >> a & 1 == 0 {
                        continue;
                    }
                    if let Some(&t) = two.get(&((1 << a) | (1 << f))) {
                        test.entry(m ^ (1 << a))
                            .or_default()
                            .insert(i, sgn(m, a) * t * if a < f { 1 } else { -1 });
                    }
                }
            }
            if v[1] == 1 {
                for (&m, &t) in &pure {
                    test.entry(m).or_default().insert(b.len(), t);
                }
            }
            for r in test.values() {
                push(&mut q, &mut visits, r.clone());
            }
            println!(
                "D2 residual {} pure pivot {} visits {visits}",
                b.len() + usize::from(v[1] == 1) - q.len(),
                q.contains_key(&b.len())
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
