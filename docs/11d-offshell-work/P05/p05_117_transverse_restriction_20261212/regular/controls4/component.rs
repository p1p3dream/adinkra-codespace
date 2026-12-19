// Wess-Zumino component counts after algebraic removals.
// Check injectivity off the origin by writing explicit left inverses.
fn main() {
    for p in [[0, 0, 0, 0], [1, 0, 0, 0], [1, 0, 0, 1], [2, -3, 5, 7]] {
        let mut d = 0;
        if let Some(a) = p.iter().position(|&i| i != 0) {
            d = 1;
            for j in 0..4 {
                let mut t = [0; 4];
                t[j] = 1;
                let h: [[i64; 4]; 4] =
                    std::array::from_fn(|u| std::array::from_fn(|v| p[u] * t[v] + p[v] * t[u]));
                let psi: [[i64; 4]; 4] =
                    std::array::from_fn(|u| std::array::from_fn(|v| p[u] * t[v]));
                for i in 0..4 {
                    assert_eq!(2 * p[a] * h[a][i] - p[i] * h[a][a], 2 * p[a] * p[a] * t[i]);
                    assert_eq!(psi[a][i], p[a] * t[i]);
                }
            }
        }
        println!(
            "{p:?}: vector {:?}, old minimal {:?}",
            [5 - d, 4],
            [10 + 4 + 2 - 4 * d, 16 - 4 * d]
        );
    }
    // A 3-form gauge symbol in eleven dimensions, exterior ranks at nonzero p
    // in coordinates with p the first basis vector.
    for j in 0..=3 {
        let basis: Vec<_> = (0u32..2048).filter(|m| m.count_ones() == j).collect();
        let n = basis.iter().filter(|&&i| i & 1 == 0).count();
        assert_eq!(n, [1, 10, 45, 120][j as usize]);
        for x in &basis {
            if x & 1 == 1 {
                assert_eq!(((x ^ 1) | 1), *x);
            }
        }
        println!(
            "form {j}: slots {}, incoming {}, quotient {n}",
            basis.len(),
            basis.len() - n
        );
    }
}
