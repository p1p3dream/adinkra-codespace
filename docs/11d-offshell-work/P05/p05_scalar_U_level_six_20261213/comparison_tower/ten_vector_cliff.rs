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

fn main() {
    for h in [[3, 1, 1, 1], [1, 1, 1, 1]] {
        let mut idx = M::new();
        for m in 0u32..65536 {
            if m.count_ones() != 3 {
                continue;
            }
            for i in 0..9 {
                if plus(weight(m, wt), axis(i)) == h {
                    idx.insert((0, i, m, 0), idx.len());
                }
            }
        }
        let n = idx.len();
        let mut rows = vec![];
        for k in [2, 3] {
            for i in 0..9 {
                for j in 0u32..512 {
                    if j.count_ones() != k {
                        continue;
                    }
                    for s in 0..16 {
                        if plus(plus(axis(i), weight(j, axis)), wt(s)) != h {
                            continue;
                        }
                        let mut row = M::new();
                        // exterior and metric contraction
                        let mate = if i == 8 { 8 } else { i ^ 4 };
                        if j >> i & 1 == 0 {
                            let d = idx.len();
                            let q = *idx.entry((k, 9, j ^ (1 << i), s)).or_insert(d);
                            row.insert(q, 2 * sgn(j, i));
                        }
                        if j >> mate & 1 != 0 {
                            let d = idx.len();
                            let q = *idx.entry((k, 9, j ^ (1 << mate), s)).or_insert(d);
                            row.insert(q, sgn(j, mate) * if i == 8 { 2 } else { 1 });
                        }
                        // skew spinor blade applied to the metric coevaluation
                        for a in 0..16 {
                            let axes = (0..9).filter(|t| j >> t & 1 == 1).collect::<Vec<_>>();
                            let mut terms = vec![(2, axes.clone())];
                            for t in 0..axes.len() {
                                for r in t + 1..axes.len() {
                                    if axes[t] < 4 && axes[t] + 4 == axes[r] {
                                        let mut v = axes.clone();
                                        v.remove(r);
                                        v.remove(t);
                                        terms.push((if r - t == 1 { -1 } else { 1 }, v));
                                    }
                                }
                            }
                            let (mut b, mut c) = (0, 0);
                            for (w, order) in terms {
                                let (mut x, mut y) = (15 - a, w * sg(a & 10));
                                for &i in order.iter().rev() {
                                    let (z, h) = op(x, i);
                                    x = z;
                                    y *= h
                                }
                                if y != 0 {
                                    if c != 0 {
                                        assert_eq!(b, x)
                                    }
                                    b = x;
                                    c += y
                                }
                            }
                            if c == 0 || a >= b || s == a || s == b {
                                continue;
                            }
                            let mask = (1 << a) | (1 << b);
                            let col = idx[&(0, i, mask | (1 << s), 0)];
                            row.insert(col, c * sgn(mask, s));
                        }
                        rows.push(row);
                    }
                }
            }
            let mut piv = M::new();
            let mut visits = 0;
            for r in rows.iter() {
                push(&mut piv, &mut visits, r.clone());
            }
            if k == 3 {
                assert_eq!(piv.len() + usize::from(h == [1; 4]), idx.len());
            }
            println!(
                "weight {h:?} H{k} triples {n} rows {} columns {} residual {} visits {visits}",
                rows.len(),
                idx.len(),
                idx.len() - piv.len()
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
