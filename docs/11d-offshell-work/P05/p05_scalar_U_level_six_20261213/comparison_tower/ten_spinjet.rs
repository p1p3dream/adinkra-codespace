// Exact Clifford controls in the same five-bit model as the charge checks.
mod spin {
    include!("neutral.rs");
    fn g(i: usize, v: S) -> S {
        if i == 10 {
            gamma(10, v)
        } else {
            sum(
                gamma(i % 5, v),
                gamma(i % 5 + 5, v),
                if i < 5 { 1 } else { -1 },
            )
        }
    }
    fn vol(mut v: S, w: usize) -> S {
        for i in 0..11 {
            if w >> i & 1 == 1 {
                v = g(i, v);
            }
        }
        v
    }
    // Degree of the Clifford word acting on the outer charge and whether
    // that word contains the distinguished momentum axis (last generator).
    pub fn test() {
        let mut rows = [[0i64; 8]; 2];
        for i in 0..2048usize {
            let col = match (i.count_ones(), i >> 10) {
                (0, 0) => 0,
                (2, 1) => 1,
                (3, 1) => 2,
                (3, 0) => 3,
                (4, 1) => 4,
                (4, 0) => 5,
                (1, 1) => 6, // negative control: allow the forbidden scalar intermediate
                _ => continue,
            };
            let j = i ^ 1024;
            let eps = if (i & 992).count_ones() % 2 == 0 {
                1
            } else {
                -1
            };
            for (r, x) in [0, 31].into_iter().enumerate() {
                for (s, t) in [(0, x), (x, 0)] {
                    rows[r][col] += vol(unit(s), i)[0] * pair(unit(t), vol(unit(x ^ 31), j)) * eps;
                }
            }
        }
        for (r, x) in [0, 31].into_iter().enumerate() {
            rows[r][7] = 2 * pair(unit(0), g(10, unit(x)));
        }
        let delta: [i64; 8] = std::array::from_fn(|i| rows[0][i] - 2 * rows[1][i]);
        assert_eq!(&delta[..6], &[0; 6]);
        assert_ne!(delta[6], 0);
        assert_eq!(delta[7], 4);
        println!("six columns, scalar control, RHS: {rows:?}; contrast {delta:?}");
    }
}
fn main() {
    spin::test();
}
