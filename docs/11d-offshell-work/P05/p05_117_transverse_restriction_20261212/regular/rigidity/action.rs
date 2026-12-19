// Independent integral Casimir control in the archived radical creator frame.
use std::fs;
type Mat = Vec<Vec<i64>>;
fn zero(n: usize) -> Mat {
    vec![vec![0; n]; n]
}
fn mul(a: &Mat, b: &Mat) -> Mat {
    let mut z = zero(a.len());
    for (i, r) in a.iter().enumerate() {
        for (k, &v) in r.iter().enumerate() {
            if v != 0 {
                for (x, &w) in z[i].iter_mut().zip(&b[k]) {
                    *x += v * w;
                }
            }
        }
    }
    z
}
fn add(a: &mut Mat, c: i64, b: &Mat) {
    for (r, s) in a.iter_mut().zip(b) {
        for (x, y) in r.iter_mut().zip(s) {
            *x += c * y;
        }
    }
}
fn scalar(n: usize, c: i64) -> Mat {
    let mut a = zero(n);
    for (i, r) in a.iter_mut().enumerate() {
        r[i] = c;
    }
    a
}
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
fn q(i: usize, m: usize) -> (usize, i64) {
    let creators = [0, 1, 2, 4, 8, 3, 5, 6];
    let k = creators
        .iter()
        .position(|&x| x == i || x == 15 - i)
        .unwrap();
    let bit = 1usize << k;
    let s = if (m & (bit - 1)).count_ones() % 2 == 0 {
        1
    } else {
        -1
    };
    (
        m ^ bit,
        match (creators[k] == i, m & bit == 0) {
            (true, true) => s,
            (false, false) => 2 * s * H[i],
            _ => 0,
        },
    )
}
fn main() {
    let raw = fs::read(std::env::args().nth(1).unwrap()).unwrap();
    let gamma = |a: usize| -> Mat {
        (0..32)
            .map(|i| {
                (0..32)
                    .map(|j| {
                        let off = 72 + 2 * (1024 * a + 32 * i + j);
                        i16::from_le_bytes([raw[off], raw[off + 1]]) as i64
                    })
                    .collect()
            })
            .collect()
    };
    let mut gam = vec![];
    for a in 2..=5 {
        for s in [1, -1] {
            let mut g = gamma(a);
            add(&mut g, s, &gamma(a + 5));
            gam.push(g);
        }
    }
    gam.push(gamma(0));
    let mut eps = vec![];
    for (a, g) in gam.iter().enumerate() {
        let gg = mul(g, g);
        let e = gg[0][0];
        assert_eq!(e.abs(), 1);
        assert_eq!(gg, scalar(32, e));
        eps.push(e);
        for f in &gam[..a] {
            let mut z = mul(g, f);
            add(&mut z, 1, &mul(f, g));
            assert_eq!(z, zero(32));
        }
    }
    let even: Vec<_> = (0usize..256).filter(|x| x.count_ones() % 2 == 0).collect();
    let sector = |m: usize| (m & 0b11100001).count_ones() as usize % 2;
    let mut c8 = zero(128);
    let mut c9 = zero(128);
    let mut ops = vec![];
    for b in 1..9 {
        for a in 0..b {
            let m = mul(&gam[a], &gam[b]);
            let mut j = zero(128);
            for i in 0..16 {
                for u in 0..32 {
                    let v = m[u][i] * H[i];
                    if v == 0 {
                        continue;
                    }
                    assert!(u < 16);
                    for (k, &mask) in even.iter().enumerate() {
                        let (p, x) = q(15 - i, mask);
                        let (r, y) = q(u, p);
                        j[r >> 1][k] += x * y * v;
                    }
                }
            }
            for i in 0..128 {
                for k in 0..128 {
                    if j[i][k] != 0 {
                        assert_eq!(sector(even[i]) ^ sector(even[k]), usize::from(b == 8));
                    }
                }
            }
            let sq = mul(&j, &j);
            let s = -eps[a] * eps[b];
            add(&mut c9, s, &sq);
            if b != 8 {
                add(&mut c8, s, &sq);
            }
            ops.push((a, b, j));
        }
    }
    // J/8 is the usual plane generator. Check its brackets, not just the squares.
    for (n, (a, b, j)) in ops.iter().enumerate() {
        for (c, d, l) in &ops[..n] {
            let mut z = mul(j, l);
            add(&mut z, -1, &mul(l, j));
            let mut term = |u: usize, v: usize, w: i64| {
                if u != v {
                    add(
                        &mut z,
                        if u < v { -8 * w } else { 8 * w },
                        &ops[u.max(v) * (u.max(v) - 1) / 2 + u.min(v)].2,
                    );
                }
            };
            if b == c {
                term(*a, *d, eps[*b]);
            }
            if a == c {
                term(*b, *d, -eps[*a]);
            }
            if b == d {
                term(*a, *c, -eps[*b]);
            }
            if a == d {
                term(*b, *c, eps[*a]);
            }
            assert!(
                z.iter().flatten().all(|&x| x == 0),
                "bracket {a} {b} {c} {d}"
            );
        }
    }
    assert!(c9 == scalar(128, 1152), "B4 diag {}", c9[0][0]);
    let mut lo = scalar(128, 960);
    add(&mut lo, -1, &c8);
    assert!(
        mul(&lo, &lo) == {
            let mut z = zero(128);
            add(&mut z, 512, &lo);
            z
        }
    );
    println!(
        "9 axes {:?}; 36 plane lifts; 630 signed brackets; B4 Casimir 1152 I",
        eps
    );
    for s in [0, 1] {
        let mut p = lo.clone();
        for (i, &x) in even.iter().enumerate() {
            if sector(x) != s {
                p[i].fill(0);
            }
        }
        assert_eq!((0..128).filter(|&i| sector(even[i]) == s).count(), 64);
        assert_eq!((0..128).map(|i| p[i][i]).sum::<i64>(), 8 * 512);
        for (_, b, j) in &ops {
            assert_eq!(mul(&p, j) == mul(j, &p), *b < 8);
        }
        println!("creator parity {s}: D4 Casimir 448 x 8, 960 x 56; scaled eight projector commutes with 28/28 D4 planes, 0/8 mixed");
    }
    let mut bad = c9.clone();
    add(&mut bad, 2 * eps[0] * eps[1], &mul(&ops[0].2, &ops[0].2));
    assert_ne!(bad, c9);
    assert_ne!(c9, scalar(128, 1152 / 4));
    println!("wrong plane sign and half generator normalization rejected");
}
