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
fn main() {
    for g in [gamma(), alternate()] {
        let mut p = [[0; 16]; 16];
        for i in 0..9 {
            for j in 0..i {
                let z = mul(g[i], g[j]);
                p[im(z, 0)][im(z, 0)] += sg(z, 0) * sg(z, 0);
            }
        }
        for i in 0..16 {
            for j in 0..16 {
                let expect = if i != j || i == 0 {
                    0
                } else if i < 8 {
                    4
                } else {
                    1
                };
                assert_eq!(p[i][j], expect);
            }
        }
        let mut b = vec![vec![0; 16]; 10];
        b[0][0] = 1;
        for i in 0..9 {
            b[i + 1][im(g[i], 0)] = sg(g[i], 0);
        }
        assert_eq!(b[0], b[9]);
        assert_eq!(reduce(&mut b, 65521), 9);
        println!(
            "axis 0: adjoint diagonal {:?}, scalar + vector image rank 9, 1 versus 4 incompatible",
            (0..16).map(|i| p[i][i]).collect::<Vec<_>>()
        );
    }
}
