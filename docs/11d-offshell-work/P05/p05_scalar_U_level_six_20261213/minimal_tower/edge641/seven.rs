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
    let g = alternate();
    let mut gram = [[0i64; 10]; 10];
    for i in [0, 1, 2, 4, 8, 11, 15] {
        for j in [0, 1, 2, 4, 8, 11, 15] {
            let v: [i64; 10] = std::array::from_fn(|b| {
                if b == 9 {
                    (i == j) as i64
                } else {
                    (im(g[b], j) == i) as i64 * sg(g[b], j)
                }
            });
            for k in 0..10 {
                for l in 0..10 {
                    gram[k][l] += v[k] * v[l];
                }
            }
        }
    }
    for k in 0..8 {
        assert!(gram[k][k] > 0);
        for j in 0..10 {
            if k != j {
                assert_eq!(gram[k][j], 0);
            }
        }
    }
    assert_eq!(gram[8][8] * gram[9][9] - gram[8][9] * gram[9][8], 48);
    println!(
        "symmetric restriction diagonals {:?}; remaining corner {:?} {:?}, determinant 48",
        (0..8).map(|i| gram[i][i]).collect::<Vec<_>>(),
        &gram[8][8..],
        &gram[9][8..]
    );
    let q = eye();
    let mut l = vec![vec![0i64; 16]; 10];
    for (i, m) in g.iter().chain([q].iter()).enumerate() {
        l[i][im(*m, 0)] = sg(*m, 0);
    }
    assert_eq!(reduce(&mut l, 65521), 9);
    println!("test q=e0: small image dimension 9; one remaining adjoint permits rank at most 25");
}
