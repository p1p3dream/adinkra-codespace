#![allow(dead_code)]
fn bin(n: i64, k: i64) -> i64 {
    if k < 0 || k > n {
        return 0;
    }
    (1..=k).fold(1, |a, i| a * (n + 1 - i) / i)
}
fn main() {
    let log = include_str!("slice.log");
    for (s, k) in [(2, 2), (3, 2), (4, 2), (3, 3)] {
        let mut rank = 0;
        let mut coeff = vec![];
        for j in 0..=k {
            let v = (-2i64).pow(j as u32)
                * (0..=k - j)
                    .map(|b| (-1i64).pow(b as u32) * bin(s - j, b) * bin(16 - s - j, k - j - b))
                    .sum::<i64>();
            coeff.push(v);
            if v != 0 {
                rank += bin(16, j) - bin(16, j - 1);
            }
        }
        let n = bin(16, k);
        assert_eq!(rank, n);
        assert!(log.contains(&format!(
            "level {s}, degree {k}, all {} relations, slice rank {rank}/{n}",
            bin(16, s)
        )));
        println!("s={s}, k={k}, differences {coeff:?}, rank {rank}");
    }
    // Independent half-spin Clifford action, on forms converted to endomorphisms
    // by applying one generator at a time, with actual sqrt(-1) mod 65537.
    let (_, o, ps) = seed();
    let mut bases = vec![vec![]; 256];
    let mut from = vec![];
    for f in std::iter::once(&o).chain(ps.iter()) {
        for x in 0..256usize {
            let mut col = vec![0i64; 256];
            for (&m, &v) in f {
                let mut a = v;
                let mut y = x;
                for j in 0..16 {
                    if m & (1 << j) != 0 {
                        let (z, c) = step(j, y);
                        a = a * c % P;
                        y = z;
                    }
                }
                col[y] = (col[y] + a) % P;
            }
            for i in (0..256).rev() {
                let u = col[i];
                if u == 0 {
                    continue;
                }
                if bases[i].is_empty() {
                    bases[i] = col;
                    break;
                }
                for j in 0..=i {
                    col[j] = (col[j] * bases[i][i] - u * bases[i][j]) % P;
                }
            }
        }
        from.push(bases.iter().filter(|v| !v.is_empty()).count());
    }
    println!("660 image chain {from:?}");
    assert_eq!(from.last(), Some(&256));
    assert!(log.contains("image rank 256/256"));
    let mut counts = [0; 4];
    let mut cuts = [0; 4];
    let raw = include_str!("cascade.log");
    for l in include_str!("one_side.log")
        .lines()
        .filter(|s| s.starts_with("pass "))
    {
        let vals = l
            .split_once('[')
            .unwrap()
            .1
            .trim_end_matches(']')
            .split(", ")
            .map(|x| x.parse::<usize>().unwrap())
            .collect::<Vec<_>>();
        let mut support = [false; 17];
        let mut r = 0;
        for (i, ln) in include_str!("../mixed/sieve.log")
            .lines()
            .filter(|s| s.starts_with("weights "))
            .enumerate()
        {
            if vals[i] == 0 {
                continue;
            }
            r = r.max(ln.as_bytes()[9] as usize - 48);
            for n in ln
                .split("layers [")
                .nth(1)
                .unwrap()
                .split(']')
                .next()
                .unwrap()
                .split(", ")
            {
                support[n.parse::<usize>().unwrap()] = true;
            }
        }
        if r >= 7 {
            continue;
        }
        let k = 8 - r;
        if !(0..=k).any(|i| (i..=16 - i).filter(|&d| !support[d]).count() <= k - i) {
            continue;
        }
        let cause = if k == 2 {
            (2..=4).find(|&s| !support[s]).map(|s| s - 2)
        } else if k == 3 && !support[3] && vals[5] == 0 {
            Some(3)
        } else {
            None
        };
        let present = raw.lines().any(|t| t == format!("left {r} {l}"));
        assert_eq!(present, cause.is_none());
        if let Some(i) = cause {
            cuts[i] += 1
        } else {
            counts[r - 5] += 1
        }
    }
    println!(
        "independent cuts {cuts:?}, widths 5,6 left {:?}",
        &counts[..2]
    );
    assert_eq!(cuts, [2, 6, 2, 7]);
    assert_eq!(counts[..2], [9, 26]);
}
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
