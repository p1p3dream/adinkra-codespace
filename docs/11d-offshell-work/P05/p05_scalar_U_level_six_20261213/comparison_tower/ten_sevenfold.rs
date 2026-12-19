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
fn lc(r: &Row) -> Row {
    let mut out = Row::new();
    for (&(s, f), &x) in r {
        for i in 0..9 {
            if f >> i & 1 == 0 {
                continue;
            }
            let (a, d) = op(s, i);
            let h = f ^ (1 << i);
            for j in 0..9 {
                if h >> j & 1 != 0 {
                    continue;
                }
                let (b, e) = op(a, if j == 8 { 8 } else { j ^ 4 });
                *out.entry((b, h | (1 << j))).or_default() +=
                    x * d * e * sgn(f, i) * sgn(h, j) * if j == 8 { 1 } else { 2 };
            }
        }
    }
    out.retain(|_, x| *x != 0);
    out
}
fn residual(r: &Row, roots: &[i64]) -> Row {
    let mut z = r.clone();
    for &t in roots {
        let mut d = lc(&z);
        for (&i, &x) in &z {
            *d.entry(i).or_default() -= t * x;
        }
        d.retain(|_, x| *x != 0);
        z = d;
    }
    z
}
mod car {
    type V = [i64; 16];
    fn basis(i: usize) -> V {
        std::array::from_fn(|j| i64::from(i == j))
    }
    fn sign(x: usize) -> i64 {
        1 - 2 * (x.count_ones() as i64 % 2)
    }
    fn g(i: usize, u: V) -> V {
        let mut z = [0; 16];
        for (j, v) in u.into_iter().enumerate() {
            if i == 8 {
                z[j] += v * sign(j);
                continue;
            }
            let b = 1 << (i % 4);
            if (j & b != 0) == (i >= 4) {
                z[j ^ b] += v * sign(j & (b - 1));
            }
        }
        z
    }
    fn pair(a: V, b: V) -> i64 {
        (0..16).map(|j| sign(j & 10) * a[j] * b[15 - j]).sum()
    }
    fn prod(w: &[usize], q: V) -> V {
        w.iter().rev().fold(q, |s, &i| g(i, s))
    }

    pub fn run() {
        let q: V = std::array::from_fn(|i| i64::from(i == 0 || i == 14));
        let axes = [1, 2, 3, 5, 6, 7, 8];
        let piv = [2, 4, 8, 12, 10, 6, 0];
        let mut mat = [[0; 7]; 7];
        for (i, &a) in axes.iter().enumerate() {
            let v = g(a, q);
            for j in (1..16).step_by(2) {
                assert_eq!(v[j], 0)
            }
            for (j, &r) in piv.iter().enumerate() {
                mat[i][j] = pair(basis(r ^ 15), v);
                assert_eq!(mat[i][j].abs(), i64::from(i == j))
            }
        }
        let det = (0..7).map(|i| mat[i][i]).product::<i64>();
        assert_eq!(det.abs(), 1);
        assert_eq!(prod(&[1, 6], basis(15))[0], 0);
        assert_ne!(prod(&[4, 1], basis(1)), [0; 16]);
        let mut bad = axes;
        bad[6] = 4;
        assert_eq!(g(bad[6], q), [0; 16]);
        println!("CAR7 diagonal metric minor {det} replacement 8 by 4 kills; demand -9 cap 7");
    }
}
fn main() {
    let mut n = 0;
    for f in (0u32..512).filter(|m| m.count_ones() == 2) {
        for i in 0..16 {
            let unit = M::from([((i, f), 1)]);
            let v = residual(&unit, &[16, 0]);
            if v.is_empty() {
                continue;
            }
            n += 1;
            assert!(residual(&v, &[7]).is_empty());
            for a in [0, 6, 8, 16, -7] {
                assert!(!residual(&v, &[a]).is_empty());
            }
        }
    }
    assert!(n > 0);
    println!("LC7 nonzero positive controls {n}, five wrong shifts rejected each");
    car::run()
}
