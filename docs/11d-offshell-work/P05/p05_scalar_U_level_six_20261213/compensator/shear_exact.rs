#![allow(dead_code)]
include!("../minimal_tower/edge641/nucleus.inc");
const P: i64 = 65537;
const I: i64 = 256;
fn power(mut x: i64, mut y: i64) -> i64 {
    let mut u = 1;
    while y > 0 {
        if y & 1 == 1 {
            u = u * x % P;
        }
        x = x * x % P;
        y /= 2;
    }
    u
}
fn step(k: usize, x: usize) -> (usize, i64) {
    let i = k % 8;
    let shift = 1 << i;
    let z = if k < 8 {
        1
    } else if x & shift == 0 {
        I
    } else {
        -I
    };
    (x ^ shift, z * (-1i64).pow((x >> (i + 1)).count_ones()))
}
fn color(x: usize) -> usize {
    let mut h = 0;
    let code = [8, 9, 10, 12, 11, 14, 15, 13];
    for i in 0..8 {
        if x >> i & 1 == 1 {
            h ^= code[i];
        }
    }
    h
}
const N: usize = 1920;
#[derive(Clone)]
struct Test {
    v: Vec<Vec<(usize, i64)>>,
    n: usize,
    neq: usize,
}
impl Test {
    fn new() -> Self {
        Self {
            v: vec![Vec::new(); N],
            n: 0,
            neq: 0,
        }
    }
    fn add(&mut self, mut row: Vec<i64>) {
        self.neq += 1;
        for j in 0..N {
            let s = row[j] % P;
            if s == 0 {
                continue;
            }
            if self.v[j].is_empty() {
                let t = power(s, P - 2);
                self.v[j] = (j..N)
                    .filter_map(|i| {
                        let v = row[i] % P * t % P;
                        if v != 0 {
                            Some((i, v))
                        } else {
                            None
                        }
                    })
                    .collect();
                self.n += 1;
                return;
            }
            for &(i, v) in &self.v[j] {
                row[i] -= s * v;
            }
        }
    }
}
fn image(g: G, i: usize) -> (usize, i64) {
    (g[i].unsigned_abs() as usize - 1, i64::from(g[i].signum()))
}
fn main() {
    let (gs, o, _) = seed();
    let mut z = vec![];
    for i in 0..16 {
        for j in 0..i {
            for x in 0..256 {
                if color(x ^ (1 << (i % 8)) ^ (1 << (j % 8))) == 0 {
                    z.push((i, j, x));
                }
            }
        }
    }
    assert_eq!(z.len(), N);
    let mut test = Test::new();
    let mut b = [0i64; N];
    for audit in [false, true] {
        for a in 0..9 {
            for d in 0..a {
                let g = mul(gs[a], gs[d]);
                let mut rows = Fmap::new();
                for (q, &(i, j, x)) in z.iter().enumerate() {
                    let (k, u) = image(g, i);
                    let (l, v) = image(g, j);
                    for (r, s, c) in [(k, j, u), (i, l, v)] {
                        if r != s {
                            rows.entry((r.max(s), r.min(s), x))
                                .or_insert_with(|| vec![0; N])[q] +=
                                if r > s { 4 * c } else { -4 * c };
                        }
                    }
                    for h in 0..16 {
                        let (t, w) = image(g, h);
                        let (y, f) = step(h, x);
                        let (r, k) = step(t, y);
                        rows.entry((i, j, r)).or_insert_with(|| vec![0; N])[q] += f * k * w;
                    }
                }
                for row in rows.into_values() {
                    if audit {
                        assert_eq!(row.iter().zip(&b).map(|(x, y)| x * y).sum::<i64>() % P, 0)
                    } else {
                        test.add(row)
                    }
                }
            }
        }
        if !audit {
            println!("color-zero pivots {} of {N}", test.n);
            assert_eq!(test.n, N - 1);
            for q in (0..N).rev() {
                let r = &test.v[q];
                b[q] = if r.is_empty() {
                    1
                } else {
                    -r[1..].iter().map(|&(i, v)| v * b[i]).sum::<i64>() % P
                };
            }
        }
    }
    println!(
        "checked 36 rotations, invariant support {}",
        b.iter().filter(|&&u| u != 0).count()
    );
    exact(&z, &b, &o, &gs);
}
type C = (i64, i64);
fn mulc(a: C, b: C) -> C {
    (a.0 * b.0 - a.1 * b.1, a.1 * b.0 + a.0 * b.1)
}
fn accum(z: &mut C, v: C) {
    z.0 += v.0;
    z.1 += v.1
}
fn dec(v: i64) -> C {
    let h = (v + 32768).rem_euclid(P) - 32768;
    let j = (h + 128).div_euclid(256);
    (h - 256 * j, j)
}
fn exact(z: &[(usize, usize, usize)], b: &[i64], o: &Form, gs: &[G]) {
    let scale = (1..=120)
        .min_by_key(|k| {
            b.iter()
                .map(|u| {
                    let (p, q) = dec(u * k);
                    p.abs() + q.abs()
                })
                .max()
                .unwrap()
        })
        .unwrap();
    let mut coeff = vec![];
    for &x in b {
        coeff.push(dec(scale * x))
    }
    println!(
        "exact lift scale {scale}, values {:?}",
        coeff
            .iter()
            .copied()
            .collect::<std::collections::BTreeSet<_>>()
    );
    for a in 0..9 {
        for d in 0..a {
            let g = mul(gs[a], gs[d]);
            let mut sums = Fmap::new();
            for (&(i, j, x), &u) in z.iter().zip(&coeff) {
                let (k, c) = image(g, i);
                let (l, v) = image(g, j);
                for (r, s, h) in [(k, j, c), (i, l, v)] {
                    if r != s {
                        accum(
                            sums.entry((r.max(s), r.min(s), x)).or_insert((0, 0)),
                            mulc(u, (if r > s { 4 * h } else { -4 * h }, 0)),
                        );
                    }
                }
                for h in 0..16 {
                    let (t, w) = image(g, h);
                    let (y, f) = step(h, x);
                    let (r, k) = step(t, y);
                    accum(
                        sums.entry((i, j, r)).or_insert((0, 0)),
                        mulc(u, mulc(dec(f), dec(k * w))),
                    );
                }
            }
            assert!(sums.values().all(|&v| v == (0, 0)));
        }
    }
    println!("all infinitesimal output entries zero over Z[i]");
    let mut cols = vec![];
    for p in [1, 3] {
        let mut d = (0, 0);
        let mut e = (0, 0);
        for (&(i, j, x), &u) in z.iter().zip(&coeff) {
            for (l, k, s) in [(i, j, 1), (j, i, -1)] {
                let (y, v) = step(l, x);
                for (&m, &val) in o {
                    let pow = 8 - 2 * (m >> 8).count_ones() as i64;
                    if pow == 0 {
                        continue;
                    }
                    let f = |mut t: usize| {
                        let mut w = (val * pow.pow(p), 0);
                        for r in (0..16).rev() {
                            if m >> r & 1 != 0 {
                                let (h, c) = step(r, t);
                                w = mulc(w, dec(c));
                                t = h;
                            }
                        }
                        (t, w)
                    };
                    let (h, w) = f(y);
                    let (t, c) = step(k, h);
                    if t == 0 {
                        accum(
                            &mut d,
                            mulc(u, mulc(w, mulc(dec(v * s * image(gs[8], l).1), dec(c)))),
                        );
                    }
                    if s == 1 {
                        let (h, w) = f(x);
                        let (a, c) = step(i, h);
                        let (t, v) = step(j, a);
                        if t == 0 {
                            accum(&mut e, mulc(u, mulc(w, mulc(dec(c * pow), dec(v)))));
                        }
                    }
                }
            }
        }
        println!("power {p} index zero: {d:?}, {e:?}");
        cols.push((d, e));
    }
    let mut det = mulc(cols[0].0, cols[1].1);
    let h = mulc(cols[1].0, cols[0].1);
    det.0 -= h.0;
    det.1 -= h.1;
    println!("exact determinant {det:?}");
    assert_eq!(
        (det.0 + 256 * det.1 - 35234 * scale * scale).rem_euclid(P),
        0
    );
    assert_ne!(det, (0, 0));
}
