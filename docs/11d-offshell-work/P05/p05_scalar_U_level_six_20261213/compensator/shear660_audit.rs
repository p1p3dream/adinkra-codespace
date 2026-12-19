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
    let mut mat = vec![vec![[0i64; 256]; 256]; 4];
    for (&m, &val) in &o {
        let h = 8 - 2 * (m >> 8).count_ones() as i64;
        for x in 0..256 {
            let (mut y, mut w) = (x, val);
            for i in (0..16).rev() {
                if m >> i & 1 != 0 {
                    let (t, u) = step(i, y);
                    w = w * u % P;
                    y = t
                }
            }
            for r in 0..4 {
                w = w * h % P;
                mat[r][x][y] = (mat[r][x][y] + w) % P;
            }
        }
    }
    let mut prev = None;
    for r in [0, 2] {
        let (mut d, mut e) = ([0i64; 256], [0i64; 256]);
        for (&(i, j, x), &u) in z.iter().zip(&b) {
            if u == 0 {
                continue;
            }
            for (l, k, s) in [(i, j, 1), (j, i, -1)] {
                let (y, v) = step(l, x);
                for h in 0..256 {
                    let (t, w) = step(k, h);
                    d[t] = (d[t] + s * u * v % P * image(gs[8], l).1 * mat[r][y][h] % P * w) % P;
                    if s == 1 {
                        let (a, f) = step(i, h);
                        let (c, g) = step(j, a);
                        e[c] = (e[c] + u * mat[r + 1][x][h] % P * f * g) % P;
                    }
                }
            }
        }
        let x = (0..256).find(|&x| d[x] != 0 || e[x] != 0).unwrap();
        println!(
            "diagonal exponent {}, index {x}, projected one-letter {}, shear {}",
            r + 1,
            d[x].rem_euclid(P),
            e[x].rem_euclid(P)
        );
        if let Some((a, h)) = prev {
            let det: i64 = a * e[x] - h * d[x];
            assert_ne!(det % P, 0);
            println!("minor {} mod {P}", det.rem_euclid(P));
        }
        prev = Some((d[x], e[x]));
    }
}
