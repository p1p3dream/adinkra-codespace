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
fn test(k: u32, t: i32) {
    let z = basis(k, t);
    let n = z.len();
    let mut rows = Fmap::new();
    for (q, &(m, x)) in z.iter().enumerate() {
        for j in (0..16).filter(|j| m >> j & 1 != 0) {
            for a in 0..9 {
                let (r, b) = gam(a, j);
                let (y, c) = rc(x, r);
                if c == 0 {
                    continue;
                }
                rows.entry((a, m ^ (1 << j), y))
                    .or_insert_with(|| vec![0i64; n])[q] += sign(m, j) * b * c;
            }
        }
    }
    let mut a = rows.into_values().collect::<Vec<_>>();
    let rank = solve(&mut a);
    if k == 2 && t == 0 {
        a.truncate(rank);
        projected(&z, &a);
    }
    println!("k={k}, target {t}, rank {rank}/{n}, residual {}", n - rank);
}
fn main() {
    for i in 0..16 {
        for j in 0..16 {
            for x in 0..256 {
                let (y, s) = rc(x, i);
                let (z, v) = rc(y, j);
                let (w, b) = rc(x, j);
                let (h, c) = rc(w, i);
                assert_eq!(s * v + b * c, if i + j == 15 { 2 * eta(i) } else { 0 });
                if s * v != 0 && b * c != 0 {
                    assert_eq!(z, h);
                }
            }
            for a in 0..9 {
                let (u, d) = gam(a, i);
                let (v, e) = gam(a, j);
                assert_eq!(
                    if u + j == 15 { d * eta(u) } else { 0 },
                    if v + i == 15 { e * eta(i) } else { 0 }
                );
            }
        }
    }
    for k in 2..=3 {
        for t in 0..=1 {
            test(k, t)
        }
    }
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
fn projected(z: &[(u32, usize)], a: &[Vec<i64>]) {
    for (name, s, roots) in [
        ("1050", 4, vec![72, 96, 128]),
        ("44+495", 4, vec![80, 96, 120]),
        ("231", 4, vec![72, 80, 120, 128]),
        ("84", 2, vec![56]),
        ("36", 2, vec![72]),
        ("4125-part", 8, vec![0, 32, 72, 80, 112, 120, 160, 168, 176]),
    ] {
        let mut bank = a.to_vec();
        let mut inputs = 0;
        let mut r = 0;
        for m in (0u32..65536)
            .map(|q| (q * 44071 + 2707) & 65535)
            .filter(|x| x.count_ones() == s)
            .take(if s == 8 { 64 } else { 140 })
        {
            let f = projector(m, &roots);
            if f.is_empty() {
                continue;
            }
            let mut eq = Fmap::new();
            for (i, &(l, x)) in z.iter().enumerate() {
                for (&w, &v) in &f {
                    let (y, b) = word(x, w);
                    if b == 0 {
                        continue;
                    }
                    let (h, c) = word(y, l);
                    if c == 0 {
                        continue;
                    }
                    let row = eq.entry(h).or_insert_with(|| vec![0i64; z.len()]);
                    row[i] = (row[i] + v * b * c) % P;
                }
            }
            bank.extend(eq.into_values());
            inputs += 1;
            if inputs % 20 == 0 {
                r = solve(&mut bank);
                bank.truncate(r);
                if r == z.len() {
                    break;
                }
            }
        }
        if r < z.len() {
            r = solve(&mut bank);
        }
        println!(
            "zero weight {name} signed inputs {inputs} combined rank {r}/{}",
            z.len()
        );
    }
}
