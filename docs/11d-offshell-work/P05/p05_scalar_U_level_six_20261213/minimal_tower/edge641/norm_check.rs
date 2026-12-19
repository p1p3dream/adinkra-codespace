#![allow(dead_code)]
include!("algebra.inc");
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
    for (grades, den, d) in [
        (vec![0, 2, 3], 4, vec![4, 1, 1]),
        (vec![1, 2, 4], 14, vec![11, 6, 2, -1]),
    ] {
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
    let two = (0u32..512)
        .filter(|x| x.count_ones() == 2)
        .collect::<Vec<_>>();
    let mut f = vec![vec![]; 576];
    let mut trace2 = 0;
    for (i, &a) in two.iter().enumerate() {
        for (j, &b) in two.iter().enumerate() {
            if (a & b).count_ones() != 1 {
                continue;
            }
            let g = mul(prod(&gs, a), prod(&gs, b));
            for x in 0..16 {
                f[16 * j + x].push((16 * i + im(g, x), -sg(g, x)));
            }
        }
    }
    let apply = |input: &Vec<i64>| {
        let mut out = vec![0; 576];
        for (j, &x) in input.iter().enumerate() {
            if x != 0 {
                for &(i, s) in &f[j] {
                    out[i] += x * s;
                }
            }
        }
        out
    };
    for j in 0..576 {
        let mut v = vec![0; 576];
        v[j] = 1;
        let w = apply(&v);
        assert_eq!(w[j], 0);
        trace2 += apply(&w)[j];
        for r in [14, 5, -2] {
            v = apply(&v).iter().zip(&v).map(|(&a, &b)| a - r * b).collect();
        }
        assert_eq!(v, [0; 576]);
    }
    assert_eq!(trace2, 16 * 196 + 128 * 25 + 432 * 4);
    println!(
        "576 columns annihilated by (x-14)(x-5)(x+2), traces 0,{trace2}; eigen counts 16,128,432"
    );
    for (num, den) in [(1, 4), (3, 7)] {
        assert_ne!(den + 5 * num, 0);
        assert_ne!(den - 2 * num, 0);
        println!(
            "T1,T2 scales {},{} over {den}",
            den + 5 * num,
            den - 2 * num
        );
    }
}
