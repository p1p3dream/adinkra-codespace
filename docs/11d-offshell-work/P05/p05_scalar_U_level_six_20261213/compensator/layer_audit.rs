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
fn main() {
    let g = gamma();
    let mut map = [0; 256];
    let mut n = [0; 16];
    for x in 0..256 {
        let c = color(x);
        map[x] = n[c];
        n[c] += 1;
    }
    assert_eq!(n, [16; 16]);
    for i in 0..16 {
        for j in 0..16 {
            for k in 0..256 {
                let h = |a, b| {
                    let (x, r) = step(a, k);
                    let (y, s) = step(b, x);
                    (y, r * s)
                };
                let ((x, u), (y, v)) = (h(i, j), h(j, i));
                assert_eq!(x, y);
                assert_eq!((u + v).rem_euclid(P), if i == j { 2 } else { 0 });
            }
        }
    }
    for (seed, increment, args) in [
        (7177u32, 31277u32, vec!["1050"]),
        (7177, 31277, vec!["231"]),
        (7177, 31277, vec!["36"]),
        (7177, 31277, vec!["660", "44+495"]),
        (1834, 22489, vec!["660", "84"]),
    ] {
        let mut piv = vec![vec![Vec::<i64>::new(); 256]; 16];
        let mut ranks = [0usize; 16];
        let mut cnt = 0;
        for mode in args {
            let (grade, roots, top, cap) = match mode {
                "770" => (4, vec![80, 120], 4096, 50),
                "1050" => (4, vec![72, 96, 128], 4096, 50),
                "44+495" => (4, vec![80, 96, 120], 4096, 50),
                "231" => (4, vec![72, 80, 120, 128], 4096, 50),
                "36" => (2, vec![72], 4096, 60),
                "84" => (2, vec![56], 4096, 60),
                "unit" => (0, vec![], 4096, 1),
                "4125" => (8, vec![0, 32, 72, 80, 112, 120, 160, 168, 176], 3840, 40),
                "8085" => (8, vec![0, 32, 72, 120, 128, 144, 168, 176], 3840, 40),
                "660" => (
                    8,
                    vec![72, 80, 112, 120, 128, 144, 160, 168],
                    4096,
                    if seed == 1834 { 19 } else { 28 },
                ),
                _ => unreachable!(),
            };
            let mut read = 0;
            for m in (0..65536u32)
                .map(|i| (i * increment + seed) & 65535)
                .filter(|x| x.count_ones() == grade)
            {
                let mut z = proj(m, &roots, &g, false);
                if grade == 8 && seed == 1834 {
                    for i in 0..(m % 3) {
                        z = act(g[((m >> i) % 9) as usize], &z);
                    }
                }
                if z.is_empty() {
                    continue;
                }
                let mut a = vec![[0i64; 256]; 256];
                for (&mask, &value) in &z {
                    for x in 0..256 {
                        let (mut y, mut w) = (x, value % P);
                        for j in (0..16).rev() {
                            if mask >> j & 1 != 0 {
                                let (t, u) = step(j, y);
                                y = t;
                                w = w * u % P;
                            }
                        }
                        a[y][x] += w;
                    }
                }
                for j in (0..256).rev() {
                    let mut r = [0i64; 256];
                    let mut block = 16;
                    for i in 0..16 {
                        let (y, k) = step(i, j);
                        for x in 0..256 {
                            if a[x][y] == 0 {
                                continue;
                            }
                            let (b, _) = step(i, x);
                            let part = color(b);
                            if block == 16 {
                                block = part;
                            }
                            assert_eq!(block, part);
                            let l = 16 * map[b] + i;
                            r[l] = k * a[x][y] % P;
                        }
                    }
                    if block == 16 {
                        continue;
                    }
                    for i in (0..256).rev() {
                        let x = r[i] % P;
                        if x == 0 {
                            continue;
                        }
                        if piv[block][i].is_empty() {
                            let q = power(x, P - 2);
                            piv[block][i] = r[..=i].iter().map(|&v| v % P * q % P).collect();
                            assert_eq!(piv[block][i][i].rem_euclid(P), 1);
                            ranks[block] += 1;
                            break;
                        }
                        for p in 0..i {
                            r[p] -= x * piv[block][i][p];
                        }
                    }
                }
                read += 1;
                cnt += 1;
                if ranks.iter().sum::<usize>() >= top || read == cap {
                    break;
                }
            }
            println!(
                "{mode} inputs {read} total {cnt}, rank {} {ranks:?}",
                ranks.iter().sum::<usize>()
            );
            if ranks.iter().sum::<usize>() == 4096 {
                break;
            }
        }
        assert_eq!(ranks, [256; 16]);
    }
}
