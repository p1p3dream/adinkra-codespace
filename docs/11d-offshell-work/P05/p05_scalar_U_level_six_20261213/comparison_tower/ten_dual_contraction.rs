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
fn blade(mask: u32, x: u32) -> (u32, i64) {
    if mask == 0 {
        return (x, 1);
    }
    let mut c = 0;
    let mut a = None;
    for i in 0..9 {
        if mask >> i & 1 == 1 {
            let (y, d) = blade(mask ^ (1 << i), x);
            let (z, s) = op(y, i);
            let h = sgn(mask, i) * s * d;
            if h != 0 {
                if let Some(u) = a {
                    assert_eq!(u, z);
                }
                a = Some(z);
                c += h;
            }
        }
    }
    (a.unwrap_or(0), c)
}
fn lam(mask: u32) -> Vec<(u32, i64)> {
    let mut v = M::new();
    for a in 0..16 {
        let (y, c) = blade(mask, 15 ^ a);
        if c == 0 {
            continue;
        }
        let s = c * sg(a & 10);
        assert_ne!(a, y);
        v.insert((y, a), s);
    }
    let mut out = vec![];
    for (&(x, y), &c) in &v {
        assert_eq!(v[&(y, x)], -c);
        if x < y {
            out.push(((1 << x) | (1 << y), c));
        }
    }
    out
}
fn van(w: u32) -> W {
    std::array::from_fn(|i| {
        if w == i as u32 {
            2
        } else if w == i as u32 + 4 {
            -2
        } else {
            0
        }
    })
}
fn main() {
    let b: Vec<_> = (0u32..512)
        .map(|i| {
            if (2..=3).contains(&i.count_ones()) {
                lam(i)
            } else {
                vec![]
            }
        })
        .collect();
    for (h, terms) in b.iter().enumerate() {
        for &(xy, _) in terms {
            assert_eq!(
                (0..16)
                    .filter(|i| xy >> i & 1 == 1)
                    .map(wt)
                    .fold([0; 4], plus),
                (0..9)
                    .filter(|i| h >> i & 1 == 1)
                    .map(van)
                    .fold([0; 4], plus)
            );
        }
    }
    for degree in [3] {
        let mut cols = M::<W, Vec<(u32, u32)>>::new();
        for w in (0u32..65536).filter(|w| w.count_ones() == 5) {
            let z = (0..16)
                .filter(|i| w >> i & 1 == 1)
                .map(wt)
                .fold([0; 4], plus);
            for i in 0..if degree == 3 { 10 } else { 9 } {
                let q = plus(z, van(i).map(|x| -x));
                if q[3] >= 0 && q.windows(2).all(|x| x[0] >= x[1]) {
                    cols.entry(q).or_default().push((i, w));
                }
            }
        }
        let mut left = 0;
        for (q, v) in cols {
            let mut piv = M::<usize, Vec<(usize, i64)>>::new();
            let mut check = 0;
            for mask in 0u32..512 {
                let mut eq = M::<u32, Vec<(usize, i64)>>::new();
                if mask.count_ones()
                    != if degree >= 3 {
                        2
                    } else if degree == 2 {
                        2
                    } else {
                        3
                    }
                {
                    continue;
                }
                for (j, &(i, w)) in v.iter().enumerate() {
                    let (h, c) = if degree >= 3 {
                        if i == 9 {
                            (mask, 1)
                        } else {
                            let j = if i == 8 { 8 } else { i ^ 4 };
                            if mask >> j & 1 != 0 {
                                continue;
                            }
                            (mask | (1 << j), sgn(mask, j) * if i == 8 { 1 } else { 2 })
                        }
                    } else {
                        if i == 8 || mask >> i & 1 == 0 || mask >> (i ^ 4) & 1 != 0 {
                            continue;
                        }
                        (mask, 1)
                    };
                    for &(xy, u) in &b[h as usize] {
                        if xy & w == 0 {
                            let s = sgn(w, xy.trailing_zeros()) * sgn(w, 31 - xy.leading_zeros());
                            eq.entry((if degree <= 2 { i << 16 } else { 0 }) | (xy | w))
                                .or_default()
                                .push((j, c * s * u));
                        }
                    }
                }
                for (_, row) in eq {
                    check += 1;
                    let mut t = vec![0; v.len()];
                    for (j, u) in row {
                        t[j] += u;
                    }
                    for i in 0..v.len() {
                        let y = t[i].rem_euclid(P);
                        if y == 0 {
                            continue;
                        }
                        if let Some(p) = piv.get(&i) {
                            for &(k, w) in p {
                                t[k] -= w * y;
                            }
                        } else {
                            let d = inv(y);
                            assert_eq!(d * y % P, 1);
                            piv.insert(
                                i,
                                (i..v.len())
                                    .filter_map(|j| {
                                        let b = t[j].rem_euclid(P) * d % P;
                                        (b != 0).then_some((j, b))
                                    })
                                    .collect(),
                            );
                            break;
                        }
                    }
                    if piv.len() == v.len() {
                        break;
                    }
                }
                if piv.len() == v.len() {
                    break;
                }
            }
            left += v.len() - piv.len();
            println!("G2 {q:?} rank {}/{} read {check}", piv.len(), v.len());
        }
        assert_eq!(left, 0);
        println!("G2 upper defect {left}");
    }
}
