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
fn main() {
    let lam = [9, -7, 5, -3, 1];
    for a in 0..16 {
        for b in 0..16 {
            assert!(proj(a, b, 6).is_empty());
        }
    }
    let head = [
        (61432, 15, -1),
        (64492, 15, 1),
        (65002, 15, -1),
        (65212, 15, 1),
        (65242, 15, -1),
        (65254, 15, -1),
        (65257, 15, -4),
        (65258, 14, -1),
        (65260, 13, 1),
        (65272, 11, 1),
        (65512, 7, 1),
    ];
    let probes = [(28656u32, 0u32), (30696, 0), (31720, 1), (32488, 3)];
    let mut result = [[0i64; 4]; 4];
    for (i, (rest, b)) in probes.into_iter().enumerate() {
        for (m, f, n) in head {
            if m & rest != rest {
                continue;
            }
            let pair = m ^ rest;
            assert_eq!(pair.count_ones(), 2);
            let x = pair.trailing_zeros();
            let y = 31 - pair.leading_zeros();
            for (a, c) in [(x, y), (y, x)] {
                // Rightmost deletion first from the lower end; reverse the two labels.
                let sign = sgn(m, c) * sgn(m ^ (1 << c), a);
                let (u, h) = op(a, 4);
                let (v, k) = op(u, 5); // reverse bivector, include sign
                for (col, j) in [0, 2, 3, 4].into_iter().enumerate() {
                    let d = (0..5)
                        .filter(|&l| l != j)
                        .map(|l| lam[j] - lam[l])
                        .product::<i64>();
                    let r = proj(f, c, j);
                    let val = r.get(&(15 - v, 15 - b)).copied().unwrap_or(0);
                    let entry = -16 * sign * h * k * sg((v ^ b) & 10) * val;
                    assert_eq!(entry % d, 0);
                    result[i][col] += n * entry / d;
                }
            }
        }
    }
    println!("spectral rows {result:?}");
    assert_eq!(
        result,
        [[0, 4, 4, -24], [0, -4, 12, 8], [0, -4, 4, 0], [-8, 0, 0, 8]]
    );
    let mut det = 0;
    for p in 0..256u32 {
        let f = |i: usize| ((p >> (2 * i)) & 3) as usize;
        if (0..4).any(|i| (0..i).any(|j| f(j) == f(i))) {
            continue;
        }
        let inv = (0..4)
            .map(|i| (0..i).filter(|&j| f(j) > f(i)).count())
            .sum::<usize>();
        det +=
            (if inv % 2 == 0 { 1 } else { -1 }) * (0..4).map(|i| result[i][f(i)]).product::<i64>();
    }
    println!("det {det}");
    assert_ne!(det, 0);
}
