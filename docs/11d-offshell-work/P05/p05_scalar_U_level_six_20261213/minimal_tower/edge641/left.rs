// Analytic contraction rank, checked on a second Clifford frame.
type Z = i64;
type Mat = [[Z; 16]; 16];
fn product(a: Mat, b: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..16).map(|k| a[i][k] * b[k][j]).sum()))
}
fn main() {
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
    // Conjugation sum spectrum on the complete orthogonal matrix basis.
    let mut basis = vec![];
    let id: Mat = std::array::from_fn(|i| std::array::from_fn(|j| Z::from(i == j)));
    let mut dims = [0; 5];
    for a in 0u32..512 {
        let k = a.count_ones();
        if k > 4 {
            continue;
        }
        let mut m = id;
        for j in 0..9 {
            if a >> j & 1 != 0 {
                m = product(m, gamma[j]);
            }
        }
        let mut y = [[0; 16]; 16];
        for g in gamma {
            let q = product(product(g, m), g);
            for i in 0..16 {
                for j in 0..16 {
                    y[i][j] += q[i][j];
                }
            }
        }
        let lambda = (-1i64).pow(k) * (9 - 2 * i64::from(k));
        assert_eq!(y, m.map(|r| r.map(|t| t * lambda)));
        dims[k as usize] += 1;
        for u in &basis {
            let u: &Mat = u;
            assert_eq!(
                m.iter()
                    .flatten()
                    .zip(u.iter().flatten())
                    .map(|(a, b)| a * b)
                    .sum::<Z>(),
                0
            );
        }
        basis.push(m);
    }
    assert_eq!(dims, [1, 9, 36, 84, 126]);
    println!("grade dimensions {dims:?}; C eigenvalues 9,-7,5,-3,1; kernel of 81-C² is the scalar");
    // L_q(x tensor u) scaled by 15
    let e = |i: usize, j: usize| Z::from(i == j);
    let f = |i: usize, j: usize, k: usize, l: usize| {
        15 * e(i, j) * e(k, l) + e(i, k) * e(j, l) - e(j, k) * e(i, l)
    };
    let mut checks = 0;
    let mut mutant = 0;
    for i in 0..16 {
        for l in 0..16 {
            assert_eq!((0..16).map(|k| f(i, k, k, l)).sum::<Z>(), 0);
            mutant += usize::from(
                (0..16)
                    .map(|k| f(i, k, k, l) + e(k, k) * e(i, l))
                    .sum::<Z>()
                    != 0,
            );
            for j in 0..16 {
                for k in 0..16 {
                    assert_eq!(f(i, j, k, l) + f(j, i, k, l), 30 * e(i, j) * e(k, l));
                    checks += 1;
                }
            }
        }
    }
    assert_eq!(mutant, 16);
    println!("{checks} polarized coefficients; 256 scalar relations; trace omission rejected on {mutant} diagonals");
}
