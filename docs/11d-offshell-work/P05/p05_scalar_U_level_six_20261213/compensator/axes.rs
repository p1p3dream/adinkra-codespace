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
fn square(g: G, mask: u32, out: &mut Form, sgn: i64) {
    let mut a = mask;
    let mut diag = 0;
    while a > 0 {
        let i = a.trailing_zeros() as usize;
        a &= a - 1;
        diag += i64::from(mul(g, g)[i].signum());
        let mut b = a;
        while b > 0 {
            let j = b.trailing_zeros() as usize;
            b &= b - 1;
            let x = g[i].unsigned_abs() as usize - 1;
            let y = g[j].unsigned_abs() as usize - 1;
            let t = mask ^ (1 << i) ^ (1 << j);
            if t & (1 << x | 1 << y) != 0 {
                continue;
            }
            let s = if x < y { 1 } else { -1 };
            *out.entry(t | (1 << x | 1 << y)).or_default() += sgn
                * 2
                * s
                * sign(t, i)
                * sign(t, j)
                * sign(t, x)
                * sign(t, y)
                * i64::from((g[i] * g[j]).signum());
        }
    }
    *out.entry(mask).or_default() += sgn * diag;
}
fn cas(g: &[G], m: u32, big: bool) -> Form {
    let mut r = Form::new();
    for i in 0..9 {
        if big {
            square(g[i], m, &mut r, 1);
        }
        for j in 0..i {
            square(mul(g[j], g[i]), m, &mut r, -1);
        }
    }
    r.retain(|_, x| *x != 0);
    r
}
fn proj(m: u32, roots: &[i64], g: &[G], big: bool) -> Form {
    let mut z = Form::from([(m, 1)]);
    for a in roots {
        let mut t = Form::new();
        for (&q, &v) in &z {
            plus(&mut t, &cas(g, q, big), v);
        }
        plus(&mut t, &z, -a);
        t.retain(|_, v| {
            *v %= P;
            *v != 0
        });
        z = t;
    }
    z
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
fn main() {
    let gs = gamma();
    let mut map = [0; 256];
    let mut n = [0; 16];
    for x in 0..256 {
        let a = color(x);
        map[x] = n[a];
        n[a] += 1;
    }
    let mut pair = [[0; 16]; 16];
    let mut count = 0;
    for i in 0..16 {
        for j in i + 1..16 {
            pair[i][j] = count;
            pair[j][i] = count;
            count += 1;
        }
    }
    for a in 0..16 {
        let mut start = Test::new();
        for g in &gs {
            for i in 0..16 {
                let mut n = 0;
                for y in 0..256 {
                    let mut row = vec![0; N];
                    let mut color0 = None;
                    for j in 0..16 {
                        if i == j {
                            continue;
                        }
                        let (x, c) = step(g[j].unsigned_abs() as usize - 1, y);
                        let h = color(x ^ (1 << (i % 8)) ^ (1 << (j % 8)));
                        assert_eq!(*color0.get_or_insert(h), h);
                        row[pair[i][j] * 16 + map[x]] =
                            c * i64::from(g[j].signum()) * if i < j { 1 } else { -1 };
                    }
                    if color0 == Some(a) {
                        start.add(row);
                        n += 1;
                    }
                }
                assert_eq!(n, 16);
            }
        }
        println!(
            "color {a} axes rank {} entries {}",
            start.n,
            start.v.iter().map(|s| s.len()).sum::<usize>()
        );
        if start.n == N {
            continue;
        }
        for (id, roots) in [
            ("1050", vec![72, 96, 128]),
            ("44+495", vec![80, 96, 120]),
            ("36", vec![72]),
            ("84", vec![56]),
        ] {
            let mut test = start.clone();
            let mut used = 0;
            for m in (0..65536u32)
                .map(|i| (i * 31277 + 7177) & 65535)
                .filter(|x| x.count_ones() == if roots.len() == 1 { 2 } else { 4 })
                .take(90)
            {
                let z = proj(m, &roots, &gs, false);
                if z.is_empty() {
                    continue;
                }
                let mut mat = vec![vec![0i64; 256]; 256];
                for (&mask, &val) in &z {
                    for y in 0..256 {
                        let (mut x, mut c) = (y, val);
                        for j in (0..16).rev() {
                            if mask >> j & 1 != 0 {
                                let (q, b) = step(j, x);
                                c = c * b % P;
                                x = q;
                            }
                        }
                        mat[y][x] += c;
                    }
                }
                let mut cols = 0;
                for y in 0..256 {
                    let mut row = vec![0i64; N];
                    let mut color0 = None;
                    for i in 0..16 {
                        for j in i + 1..16 {
                            let (s, b) = step(j, y);
                            let (t, d) = step(i, s);
                            for x in 0..256 {
                                let w = mat[t][x];
                                if w % P == 0 {
                                    continue;
                                }
                                let h = color(x ^ (1 << (i % 8)) ^ (1 << (j % 8)));
                                assert_eq!(*color0.get_or_insert(h), h);
                                row[pair[i][j] * 16 + map[x]] = w % P * b * d % P;
                            }
                        }
                    }
                    if color0 == Some(a) {
                        test.add(row);
                        cols += 1;
                    }
                }
                assert!(cols <= 16);
                used += 1;
                if test.n == N {
                    break;
                }
            }
            println!("{a} {id} inputs {used} rank {} of {N}", test.n);
        }
    }
}
