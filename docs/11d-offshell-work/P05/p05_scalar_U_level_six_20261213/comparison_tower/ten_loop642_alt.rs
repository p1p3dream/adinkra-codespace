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
    pub fn check() {
        let mut mat = [[0i128; 3]; 3];
        for (r, x) in [0usize, 7, 15].into_iter().enumerate() {
            for (s, t) in [(x, 0), (0, x)] {
                for i in 0..2048usize {
                    if let Some(j) = [1, 3, 4].iter().position(|&k| k == i.count_ones()) {
                        let eps = if (i & 992).count_ones() % 2 == 0 {
                            1
                        } else {
                            -1
                        };
                        mat[r][j] +=
                            (eps * vol(unit(s), i)[0] * pair(unit(t), vol(unit(31 ^ x), i)))
                                as i128;
                    }
                }
            }
        }
        assert_eq!(mat, [[-2, -10, 20], [1, -9, 6], [-1, 3, 18]]);
        let mut diff = mat;
        diff[2][1] *= -1;
        assert_ne!(diff, mat);
        println!("wedge operators: {mat:?}");
        // Gamma-trace projection at a unit axis on the vector input p
        for j in 0..32 {
            let mut a = [0; 32];
            for i in 0..11 {
                a = sum(
                    a,
                    g(i, g(i, unit(j))),
                    if (5..10).contains(&i) { -1 } else { 1 },
                );
            }
            assert_eq!(a[j], 11);
            assert_eq!(a.iter().filter(|&&x| x != 0).count(), 1);
        }
        println!("all 32 gamma contractions normalize to 11");
    }
}
fn main() {
    spin::check()
}
