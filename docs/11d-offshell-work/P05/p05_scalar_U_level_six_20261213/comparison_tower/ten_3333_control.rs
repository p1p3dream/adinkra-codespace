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

fn blade(a: u32, b: u32, i: u32, j: u32) -> i64 {
    let (p, x) = op(a, j);
    let (q, y) = op(p, i);
    let metric2 = if i == 8 && j == 8 {
        2
    } else {
        i64::from(i < 8 && j == (i ^ 4))
    };
    sg(b & 10) * (2 * x * y * i64::from(q + b == 15) - metric2 * i64::from(a + b == 15))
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
    cols.reverse();
    let mut occ = M::<_, M<usize, i64>>::new();
    let mut pairs = M::<_, M<usize, i64>>::new();
    for (k, &(m, f)) in cols.iter().enumerate() {
        for a in 0..16 {
            if m >> a & 1 == 0 {
                continue;
            }
            for i in 0..9 {
                let (x, h) = op(a, i);
                if f + x == 15 && h != 0 {
                    occ.entry((m ^ (1 << a), i))
                        .or_default()
                        .insert(k, h * sg(f & 10) * sgn(m, a));
                }
            }
            for b in a + 1..16 {
                if m >> b & 1 == 0 {
                    continue;
                }
                let rest = m ^ (1 << a) ^ (1 << b);
                for z in 0..=1 {
                    let mut v = 0;
                    for i in 0..9 {
                        if z == 1 && i != 4 {
                            continue;
                        }
                        for j in 0..9 {
                            let (r, c) = if z == 1 {
                                (0, 1)
                            } else {
                                let (p, u) = op(0, dual(i));
                                (p, u * mu(i))
                            };
                            let (t, e) = op(r, dual(j));
                            if f + t == 15 {
                                v += blade(a, b, i, j) * sg(f & 10) * c * e * mu(j);
                            }
                        }
                    }
                    if v != 0 {
                        pairs
                            .entry((z, rest))
                            .or_default()
                            .insert(k, v * sg(m >> (a + 1)) * sg(m >> (b + 1)));
                    }
                }
            }
        }
    }
    let mut piv = M::new();
    let mut visits = 0;
    for r in occ.into_values().rev() {
        push(&mut piv, &mut visits, r)
    }
    println!("occupied G1 {} of {}", piv.len(), cols.len());
    assert_eq!(piv.len(), 10);
    for z in 0..=1 {
        let mut p = piv.clone();
        for (&(w, m), r) in &pairs {
            if z == w && m == [32488, 32232][z as usize] {
                let n = p.len();
                push(&mut p, &mut visits, r.clone());
                if p.len() > n {
                    println!("V{z} rest {m} row {r:?}");
                }
            }
        }
        assert_eq!(p.len(), 11);
        println!("V{z} rank {}", p.len());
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
