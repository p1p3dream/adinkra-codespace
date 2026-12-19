#![allow(dead_code)]
include!("../minimal_tower/edge641/nucleus.inc");
const P: i64 = 65521;
fn eta(j: usize) -> i64 {
    (-1i64).pow((j & 10).count_ones())
}
fn gam(a: usize, j: usize) -> (usize, i64) {
    if a == 8 {
        return (j, (-1i64).pow(j.count_ones()));
    }
    let i = a / 2;
    (
        j ^ (1 << i),
        sign(j as u32, i)
            * if a % 2 == 1 && j & (1 << i) != 0 {
                -1
            } else {
                1
            },
    )
}
// Row times Clifford letter. {c_i,c_j}=2 B_ij.
fn rc(x: usize, j: usize) -> (usize, i64) {
    let i = if j < 8 { j } else { 15 - j };
    let bit = 1 << i;
    if (x & bit != 0) != (j < 8) {
        return (x, 0);
    }
    (
        x ^ bit,
        sign(x as u32, i) * if j < 8 { 1 } else { 2 * eta(j) },
    )
}
fn weight(m: u32, x: usize) -> [i32; 4] {
    std::array::from_fn(|a| {
        let w = |j: i32| 1 - 2 * ((j >> a) & 1);
        (0..16).filter(|&i| m >> i & 1 != 0).map(w).sum::<i32>()
            - (0..8).filter(|&i| x >> i & 1 != 0).map(w).sum::<i32>()
            + if a == 3 { 4 } else { 0 }
    })
}
fn basis(k: u32, t: i32) -> Vec<(u32, usize)> {
    let mut z = vec![];
    for m in (0..65536u32).filter(|x| x.count_ones() == k) {
        for x in 0..256 {
            if weight(m, x) == [t; 4] {
                z.push((m, x))
            }
        }
    }
    z
}
fn solve(rows: &mut [Vec<i64>]) -> usize {
    let mut n = 0;
    for j in 0..rows[0].len() {
        let Some(i) = (n..rows.len()).find(|&i| rows[i][j] % P != 0) else {
            continue;
        };
        rows.swap(n, i);
        for i in n + 1..rows.len() {
            let b = rows[i][j];
            if b == 0 {
                continue;
            }
            let a = rows[n][j];
            for h in j..rows[i].len() {
                rows[i][h] = (rows[i][h] * a - rows[n][h] * b) % P;
            }
        }
        n += 1;
    }
    n
}
// antisymmetric input acts on a row by exterior quantization
fn word(mut x: usize, m: u32) -> (usize, i64) {
    let mut u = 1;
    for j in 0..8 {
        if m >> j & 1 == 0 {
            continue;
        }
        let h = 15 - j;
        if m >> h & 1 != 0 {
            u *= eta(j) * if x >> j & 1 == 0 { -1 } else { 1 };
            u *= sign(m, h) * sign(m, j) * (-1);
        } else {
            let (y, c) = rc(x, j);
            x = y;
            u *= c;
        }
    }
    for j in 8..16 {
        if m >> j & 1 != 0 && m >> (15 - j) & 1 == 0 {
            let (y, c) = rc(x, j);
            x = y;
            u *= c;
        }
    }
    (x, u)
}
fn projector(m: u32, roots: &[i64]) -> Form {
    let mut f = Form::from([(m, 1)]);
    for &root in roots {
        let mut ff = Form::new();
        plus(&mut ff, &f, -root);
        for i in 0..9 {
            for j in 0..i {
                let g = std::array::from_fn(|k| {
                    let (x, b) = gam(j, k);
                    let (y, c) = gam(i, x);
                    ((y as i64 + 1) * b * c) as i32
                });
                plus(
                    &mut ff,
                    &act(g, &act(g, &f)),
                    if (i + j) % 2 == 1 { 1 } else { -1 },
                );
            }
        }
        ff.retain(|_, u| {
            *u %= P;
            *u != 0
        });
        f = ff;
    }
    f
}
fn rot(a: usize, b: usize) -> G {
    std::array::from_fn(|k| {
        let (x, u) = gam(a, k);
        let (y, v) = gam(b, x);
        (y as i32 + 1) * (u * v) as i32
    })
}
fn check(z: &[(u32, usize)], v: Option<&[i64]>) -> Vec<Vec<i64>> {
    let mut rows = vec![];
    for i in 0..9 {
        for j in 0..i {
            let g = rot(i, j);
            let mut map = Fmap::new();
            for (q, &(m, x)) in z.iter().enumerate() {
                for (l, t) in act(g, &Form::from([(m, 1)])) {
                    map.entry((l, x)).or_insert_with(|| vec![0; z.len()])[q] += 4 * t;
                }
                for a in 0..16 {
                    let (y, u) = rc(x, g[a].unsigned_abs() as usize - 1);
                    let (h, w) = rc(y, 15 - a);
                    if u * w != 0 {
                        map.entry((m, h)).or_insert_with(|| vec![0; z.len()])[q] -=
                            i64::from(g[a].signum()) * u * w * eta(a);
                    }
                }
            }
            for r in map.into_values() {
                if let Some(b) = v {
                    assert_eq!(r.iter().zip(b).map(|(x, y)| x * y).sum::<i64>() % P, 0);
                } else {
                    rows.push(r)
                }
            }
        }
    }
    rows
}
fn inv(a: i64) -> i64 {
    let mut b = 1;
    for _ in 0..P - 2 {
        b = b * a % P
    }
    b
}
fn main() {
    let z = basis(2, 0);
    let mut rows = check(&z, None);
    let rank = solve(&mut rows);
    assert_eq!(rank + 1, z.len());
    let mut b = vec![1; z.len()];
    for r in rows[..rank].iter().rev() {
        let i = r.iter().position(|&a| a % P != 0).unwrap();
        b[i] = -(r[i + 1..]
            .iter()
            .zip(&b[i + 1..])
            .map(|(x, y)| x * y)
            .sum::<i64>()
            % P)
            * inv(r[i])
            % P;
    }
    check(&z, Some(&b));
    println!(
        "invariant {rank}/{}, {} nonzero; checked 36 rotations",
        z.len(),
        b.iter().filter(|&&x| x != 0).count()
    );
    let roots = [32, 72, 80, 112, 120, 128, 144, 160, 168, 176];
    let o = (0..65536u32)
        .filter(|m| {
            m.count_ones() == 8
                && (0..4).all(|a| {
                    (0..16)
                        .filter(|&j| m >> j & 1 != 0 && j >> a & 1 != 0)
                        .count()
                        == 4
                })
        })
        .map(|m| projector(m, &roots))
        .find(|f| !f.is_empty())
        .unwrap();
    for i in 0..9 {
        for j in 0..i {
            assert!(act(rot(i, j), &o).values().all(|t| t % P == 0));
        }
    }
    let gs: Vec<G> = (0..9)
        .map(|a| {
            std::array::from_fn(|i| {
                let (h, u) = gam(a, i);
                (h as i32 + 1) * u as i32
            })
        })
        .collect();
    let mut tests = vec![o.clone()];
    for &f in &gs {
        tests.push(act(f, &o));
    }
    for i in 0..9 {
        for j in 0..=i {
            tests.push(act(gs[i], &tests[j + 1]));
        }
    }
    let mut pivot = None;
    let mut ok = false;
    let mut scalar = false;
    for (p, m) in tests.iter().enumerate() {
        let mut e = [0i64; 256];
        let mut d = [[0i64; 256]; 16];
        for (&(l, x), &a) in z.iter().zip(&b) {
            if a == 0 {
                continue;
            }
            for (&w, &v) in m {
                let (y, c) = word(x, w);
                if c == 0 {
                    continue;
                }
                let r = v % P * c % P * a % P;
                let (t, f) = word(y, l);
                e[t] = (e[t] + r * f) % P;
                for i in (0..16).filter(|i| l >> i & 1 == 1) {
                    let j = (l ^ (1 << i)).trailing_zeros() as usize;
                    let (t, f) = rc(y, j);
                    d[i][t] = (d[i][t] + sign(l, i) * r * f) % P;
                }
            }
        }
        if !scalar {
            if let Some(i) = e.iter().position(|a| *a != 0) {
                println!(
                    "degree two nonzero row={p}, x={i} residue {}",
                    e[i].rem_euclid(P)
                );
                scalar = true;
            }
        }
        for i in 0..16 {
            let mut upper = [0; 256];
            for (x, &a) in e.iter().enumerate() {
                let (y, u) = rc(x, 15 - i);
                upper[y] = (upper[y] + eta(i) * a * u) % P;
            }
            for j in 0..256 {
                let s = d[i][j];
                let t = upper[j];
                if let Some((a, h)) = pivot {
                    let det: i64 = a * t - h * s;
                    if !ok && det % P != 0 {
                        println!(
                            "radical independent row={p} i={i} x={j}, {s} {t}, det {}",
                            det.rem_euclid(P)
                        );
                        ok = true
                    }
                } else if s != 0 {
                    pivot = Some((s, t));
                    println!("first row={p} i={i} x={j} {s} {t}");
                }
            }
        }
    }
    println!("scalar seen {scalar}, radical gain {ok}");
}
