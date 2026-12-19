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

fn main() {
    // Form generators are mutually orthogonal, so a blade needs no trace terms.
    for axes in [vec![4], vec![4, 1], vec![4, 1, 6], vec![4, 1, 2, 7]] {
        let min_keep = if axes.len() >= 3 {
            axes.len() - 1
        } else {
            axes.len()
        };
        for sub in 0..1u32 << axes.len() {
            if sub.count_ones() < min_keep as u32 {
                continue;
            }
            for s in [0u32, 14] {
                let (mut a, mut c) = (s, 1);
                for (j, &i) in axes.iter().enumerate().rev() {
                    if sub >> j & 1 != 0 {
                        let (b, t) = op(a, i);
                        a = b;
                        c *= t;
                    }
                }
                assert_eq!(c, 0);
            }
            println!("blade {axes:?} subset {sub} zero");
        }
    }
    // For j=4 omit axis 4 and replace the vacuum by the point 8:
    // this is a nonzero product, hence the reader does not vanish identically.
    let mut s = 8;
    let mut c = 1;
    for i in [7, 2, 1] {
        let (a, d) = op(s, i);
        s = a;
        c *= d;
    }
    assert_eq!(s, 6);
    assert_eq!(c.abs(), 1);
    println!("control to {s}: {c}");
    let y = [(1, 1), (2, -16), (-2, 9), (-2, -16), (1, 2)];
    for i in 0..5 {
        for j in i + 1..5 {
            let det = y[i].0 * y[j].1 - y[j].0 * y[i].1;
            assert_ne!(det, 0);
            println!("pair {i}{j}: {det}");
        }
    }
}
