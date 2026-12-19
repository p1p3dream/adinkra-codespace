#![allow(dead_code)]
include!("../minimal_tower/edge641/algebra.inc");
type Z = i64;
type Mat = [[Z; 16]; 16];
fn product(a: Mat, b: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..16).map(|k| a[i][k] * b[k][j]).sum()))
}
fn alternate() -> Vec<G> {
    let mut gamma = [[[0; 16]; 16]; 9];
    // Symmetric real Clifford frame from binary X,Z products found by a
    // small consistency search on F2^6: seven skew matrices on 8.
    let skew: Vec<usize> = (1usize..64)
        .filter(|&t| ((t & 7) & (t >> 3)).count_ones() % 2 == 1)
        .collect();
    let mut chosen = vec![];
    fn pick(allow: &[usize], w: &mut Vec<usize>) -> bool {
        if w.len() == 7 {
            return true;
        }
        for (i, &t) in allow.iter().enumerate() {
            let ok: Vec<_> = allow[i + 1..]
                .iter()
                .copied()
                .filter(|&u| (((t & 7) & (u >> 3)) ^ ((u & 7) & (t >> 3))).count_ones() % 2 == 1)
                .collect();
            w.push(t);
            if pick(&ok, w) {
                return true;
            }
            w.pop();
        }
        false
    }
    assert!(pick(&skew, &mut chosen));
    chosen.push(0);
    for j in 0..8 {
        let t = chosen[j];
        for k in 0..8 {
            let s = (-1i64).pow((k & (t >> 3)).count_ones());
            let i = k ^ (t & 7);
            gamma[j][i + 8][k] = s;
            gamma[j][k][i + 8] = s;
        }
    }
    for k in 0..16 {
        gamma[8][k][k] = if k < 8 { 1 } else { -1 };
    }
    for i in 0..9 {
        for j in 0..9 {
            let a = product(gamma[i], gamma[j]);
            let b = product(gamma[j], gamma[i]);
            for r in 0..16 {
                for s in 0..16 {
                    assert_eq!(a[r][s] + b[r][s], 2 * Z::from(i == j && r == s));
                }
            }
        }
    }
    gamma
        .iter()
        .map(|g| std::array::from_fn(|j| (0..16).map(|i| (i as i32 + 1) * g[i][j] as i32).sum()))
        .collect()
}
fn det(x: [i64; 3], y: [i64; 3], z: [i64; 3]) -> i64 {
    (0..3)
        .map(|i| x[i] * (y[(i + 1) % 3] * z[(i + 2) % 3] - y[(i + 2) % 3] * z[(i + 1) % 3]))
        .sum()
}
fn main() {
    let gs = alternate();
    let a = 3;
    for (grades, den, d) in [(vec![0, 1, 2, 3], 4, vec![4, 0, 1, 1])] {
        let mut slots = Fmap::<_, Vec<G>>::new();
        for m in 0..512u32 {
            if grades.contains(&m.count_ones()) {
                let g = mul(prod(&gs, a), prod(&gs, m));
                if mul(g, g) == eye().map(|x| -x) {
                    slots
                        .entry((m.count_ones(), (m & a).count_ones()))
                        .or_default()
                        .push(g);
                }
            }
        }
        let mut rows = vec![];
        for x in 0..16 {
            for y in x..16 {
                let mut eq = vec![vec![0; d.len() + 1]; 256];
                for (k, set) in slots.values().enumerate() {
                    for &g in set {
                        let i = im(g, x);
                        let j = im(g, y);
                        let s = sg(g, x) * sg(g, y);
                        eq[16 * i + j][k] += s;
                        eq[16 * j + i][k] += s;
                    }
                }
                let l = d.len();
                if x == y {
                    for k in 0..16 {
                        eq[17 * k][l] = 2;
                    }
                }
                eq[16 * x + y][l] -= 1;
                eq[16 * y + x][l] -= 1;
                for row in eq {
                    assert_eq!(
                        row.iter().zip(&d).map(|(x, y)| x * y).sum::<i64>(),
                        den * row[l]
                    );
                    if row.iter().any(|&a| a != 0) {
                        rows.push(row);
                    }
                }
            }
        }
        assert_eq!(reduce(&mut rows, 32003), d.len());
        println!(
            "grades {grades:?}: {} literal nonempty equations, unique solution {d:?}/{den}",
            rows.len()
        );
    }
    for (bank, scale) in [
        (include_str!("../minimal_tower/edge641/flip.log"), 1i64),
        (include_str!("../minimal_tower/edge641/flip_check.log"), 2),
    ] {
        let line = bank.lines().find(|x| x.starts_with("q2 D=")).unwrap();
        let g: Vec<i64> = line
            .split_once("flip Gram ")
            .unwrap()
            .1
            .split(|x: char| !x.is_ascii_digit() && x != '-')
            .filter(|x| !x.is_empty())
            .map(|x| x.parse().unwrap())
            .collect();
        assert_eq!(g.len(), 9);
        for r in 0..3 {
            for c in 0..3 {
                assert_eq!(g[3 * r + c], g[3 * c + r]);
            }
        }
        let a = g[0] * g[8] - g[2] * g[6];
        let b = g[1] * g[5] - g[2] * g[4];
        assert_eq!(
            (a, b),
            (-31457280 * scale * scale, -52428800 * scale * scale)
        );
        println!("swap scale {scale} mixed 24x24 {a}, 23x34 {b}");
    }
    let mut pairs = Vec::new();
    for x in 0u32..32 {
        for y in 0u32..32 {
            // b dual to b*, a to a*. Masks on the four lines.
            let m = [22, x, 22, y];
            if !m
                .iter()
                .all(|k| [13, 15, 22, 26, 28, 29, 30, 31].contains(k))
            {
                continue;
            }
            if x & 16 != 0 || y & 4 != 0 {
                continue;
            }
            if (2..5).any(|j| m.iter().map(|k| k >> j & 1).sum::<u32>() > [3, 2, 3][j - 2]) {
                continue;
            }
            if [(22u32, 22u32), (x, y)].iter().any(|(r, s)| {
                (0..4).any(|j| (r >> j | s >> (j + 1)) & 1 == 0 || (s >> j | r >> (j + 1)) & 1 == 0)
            }) {
                continue;
            }
            pairs.push(m);
        }
    }
    assert_eq!(pairs, vec![[22, 15, 22, 26]]);
    println!("paired masks by basis [a,b,a*,b*]: {pairs:?}");
}
