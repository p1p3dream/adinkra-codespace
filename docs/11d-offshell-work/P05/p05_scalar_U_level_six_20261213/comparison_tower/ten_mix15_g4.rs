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
fn probe(a: u32, b: u32, f: u32, u: u32) -> [i64; 4] {
    let mut r = [0; 4];
    for n in [4u32, 5] {
        for m in 0u32..1 << n {
            if m.count_ones() != 2 {
                continue;
            }
            let mut is = vec![];
            let mut js = vec![];
            let mut sign = 1;
            for i in 0..n {
                if m >> i & 1 == 1 {
                    is.push(4 + i);
                    if js.len() % 2 == 1 {
                        sign = -sign
                    }
                } else {
                    js.push(4 + i)
                }
            }
            if n == 5 {
                r[1] += sign * form(a, b, &is) * form(f, u, &js);
                r[2] += sign * form(a, b, &js) * form(f, u, &is);
            } else {
                r[0] += sign * form(a, b, &is) * form(f, u, &js);
                for h in 0..9 {
                    r[3] += sign
                        * mu(h)
                        * form(a, b, &[is[0], is[1], h])
                        * form(f, u, &[js[0], js[1], dual(h)]);
                }
            }
        }
    }
    r
}
fn main() {
    let mut cols = vec![];
    for m in 0u32..65536 {
        if m.count_ones() != 12 {
            continue;
        }
        for f in 0..16 {
            if plus(weight(m, wt), wt(f)) == [3; 4] {
                cols.push((m, f));
            }
        }
    }
    assert_eq!(cols.len(), 11);
    let mut occ = M::<_, M<usize, i64>>::new();

    for (k, &(m, f)) in cols.iter().enumerate() {
        for a in 0..16 {
            if m >> a & 1 == 0 {
                continue;
            }
            for i in 0..9 {
                let (x, h) = op(a, i);
                if x + f == 15 && h != 0 {
                    occ.entry((m ^ (1 << a), i))
                        .or_default()
                        .insert(k, h * sg(f & 10) * sgn(m, a));
                }
            }
        }
    }
    let mut piv = M::new();
    let mut visits = 0;
    for r in occ.values() {
        push(&mut piv, &mut visits, r.clone())
    }
    assert_eq!(piv.len(), 10);
    let mut y = vec![0; 11];
    y[(0..11).find(|k| !piv.contains_key(k)).unwrap()] = 1;
    for (&i, r) in piv.iter().rev() {
        let x = -r.iter().map(|(&j, &v)| y[j] * v).sum::<i64>();
        y[i] = (x + P / 2).rem_euclid(P) - P / 2;
    }
    for r in occ.values() {
        assert_eq!(r.iter().map(|(&j, &v)| y[j] * v).sum::<i64>(), 0);
    }
    println!("head {cols:?} {y:?}");
    let mut mixed = M::<_, [i64; 4]>::new();
    let mut pure = M::<u32, [i64; 4]>::new();
    for (&(m, f), &coef) in cols.iter().zip(&y) {
        for a in 0..16 {
            if m >> a & 1 == 0 {
                continue;
            }
            let n = m ^ (1 << a);
            for b in 0..a {
                if n >> b & 1 == 0 {
                    continue;
                }
                let r = n ^ (1 << b);
                let w = coef * sgn(m, a) * sgn(n, b);
                for u in 0..16 {
                    let p = probe(a, b, f, u);
                    let row = mixed.entry((r, u)).or_default();
                    for j in 0..4 {
                        row[j] += w * p[j]
                    }
                    if r >> u & 1 != 0 {
                        for i in 0..4 {
                            pure.entry(r ^ (1 << u)).or_default()[i] += w * sgn(r, u) * p[i];
                        }
                    }
                }
            }
        }
    }
    let mut rank = M::new();
    for (&k, z) in &mixed {
        let before = rank.len();
        push(
            &mut rank,
            &mut visits,
            z.iter().copied().enumerate().collect(),
        );
        if rank.len() > before {
            println!("pivot {k:?} {z:?}")
        }
    }
    println!("mixed {}", rank.len());
    rank.clear();
    for (m, r) in pure {
        let d = rank.len();
        push(&mut rank, &mut visits, r.into_iter().enumerate().collect());
        if rank.len() != d {
            println!("pure {m} {r:?}")
        }
    }
    println!("pure {}", rank.len());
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
