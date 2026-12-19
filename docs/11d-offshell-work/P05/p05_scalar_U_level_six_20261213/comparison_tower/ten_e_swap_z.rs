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
    for (&(a, b), &x) in r {
        for i in 0..9 {
            let (u, d) = op(a, i);
            let (v, e) = op(b, if i == 8 { 8 } else { i ^ 4 });
            *out.entry((u, v)).or_default() += x * d * e * if i == 8 { 1 } else { 2 }
        }
    }
    out.retain(|_, x| *x != 0);
    out
}
fn proj(a: u32, b: u32, i: usize) -> Row {
    let mut y = Row::from([((a, b), 1)]);
    for (h, w) in [9, -7, 5, -3, 1].into_iter().enumerate() {
        if i == h {
            continue;
        }
        let mut z = lc(&y);
        for (&k, &x) in &y {
            *z.entry(k).or_default() -= w * x
        }
        z.retain(|_, x| *x != 0);
        y = z
    }
    y
}
type T = (u32, u32, u32);
type U = M<T, i64>;
fn shift(u: &U, k: i64) -> U {
    let mut res = U::new();
    for (&(a, b, c), &x) in u {
        for ((i, j), d) in lc(&Row::from([((b, c), x)])) {
            *res.entry((a, i, j)).or_default() += d;
        }
        *res.entry((a, b, c)).or_default() -= k * x;
    }
    res.retain(|_, x| *x != 0);
    res
}
fn raise(u: &U, j: u32) -> U {
    let mut res = U::new();
    for (&(a, b, c), &x) in u {
        for p in 0..3 {
            let mut v = [a, b, c];
            let (s, d) = op(v[p], if j == 3 { 8 } else { j + 5 });
            let (t, e) = op(s, j);
            v[p] = t;
            *res.entry((v[0], v[1], v[2])).or_default() += x * d * e;
        }
    }
    res.retain(|_, x| *x != 0);
    res
}
fn main() {
    let mut paths = vec![];
    let v = [3, 1, 1, 1];
    for lam in [-7, 5, -3, 1] {
        let mut b = vec![];
        for f in 0..16 {
            for r in 0..16 {
                for s in 0..16 {
                    if plus(plus(wt(r), wt(s)), wt(f)) == v {
                        b.push((r, s, f));
                    }
                }
            }
        }
        let n = b.len();
        let mut rows = M::<(u32, T), Vec<i64>>::new();
        for (i, &t) in b.iter().enumerate() {
            let u = U::from([(t, 1)]);
            for j in 0..5 {
                for (z, x) in if j == 4 { shift(&u, lam) } else { raise(&u, j) } {
                    rows.entry((j, z)).or_insert(vec![0; n])[i] = x;
                }
            }
        }
        let mut piv = M::<usize, Vec<i64>>::new();
        for mut row in rows.into_values() {
            for i in 0..n {
                let c = row[i].rem_euclid(P);
                if c == 0 {
                    continue;
                }
                if let Some(y) = piv.get(&i) {
                    for k in i..n {
                        row[k] = (row[k] - y[k] * c) % P;
                    }
                } else {
                    let a = inv(c);
                    for x in &mut row {
                        *x = *x * a % P;
                    }
                    piv.insert(i, row);
                    break;
                }
            }
        }
        assert_eq!(piv.len() + 1, n);
        let free = (0..n).find(|i| !piv.contains_key(i)).unwrap();
        let mut sol = vec![0; n];
        sol[free] = 1;
        for (&i, r) in piv.iter().rev() {
            sol[i] = -r.iter().zip(&sol).map(|(x, y)| x * y).sum::<i64>() % P;
        }
        let u = (1..500)
            .map(|k| {
                b.iter()
                    .zip(&sol)
                    .filter_map(|(&t, x)| {
                        let y = (k * x + P / 2).rem_euclid(P) - P / 2;
                        (y != 0).then_some((t, y))
                    })
                    .collect::<U>()
            })
            .min_by_key(|y| y.values().map(|x| x.abs()).sum::<i64>())
            .unwrap();
        assert!(
            !u.is_empty() && shift(&u, lam).is_empty() && (0..4).all(|j| raise(&u, j).is_empty())
        );
        println!("{lam} {u:?}");
        paths.push(u);
    }
    let mut mat = [[0i64; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            mat[i][j] = paths[i]
                .iter()
                .map(|(&(a, b, c), &x)| x * paths[j].get(&(b, a, c)).copied().unwrap_or(0))
                .sum();
        }
    }
    println!("swap {mat:?}");
    let mut rows = [[0i64; 3]; 3];
    for j in 1..4 {
        let mut e = 0;
        let mut gram = 0;
        for (&(a, b, c), &x) in &paths[j] {
            gram += x * paths[0].get(&(c, a, b)).copied().unwrap_or(0);
            let (p, y) = op(a, 4);
            if p + b == 15 && c == 15 {
                e += x * y * sg(b & 10);
            }
        }
        println!("channel {j} E {e} perm {gram}");
        rows[0][j - 1] = mat[1][j];
        rows[1][j - 1] = mat[2][j];
        rows[2][j - 1] = e;
    }
    let [a, b, c] = rows;
    let det = (0..3)
        .map(|i| a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3]))
        .sum::<i64>();
    println!("rows {rows:?} det {det}");
    assert_ne!(det, 0);
}
