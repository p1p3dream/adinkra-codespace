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
        let mut mat = [[0i128; 5]; 3];
        for (r, x) in [0usize, 7, 15].into_iter().enumerate() {
            for (s, t) in [(x, 0), (0, x)] {
                for i in 0..2048usize {
                    if let Some(j) = [1, 3, 4, 0, 2].iter().position(|&k| k == i.count_ones()) {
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
        assert_eq!(
            mat,
            [[-2, -10, 20, 2, 10], [1, -9, 6, 1, -1], [-1, 3, 18, 1, -3]]
        );
        println!("wedge operators: {mat:?}");
        for [v, x, y, s, h] in mat {
            assert_eq!(v * 15 + x * 2 + y + h * 3, 0);
            assert_eq!(x - y + 15 * s, 0);
        }
        let mut n = 0;
        for a in 0..32 {
            for v in 0..11 {
                let mut w = [0; 32];
                let mut wrong = [0; 32];
                for j in 0..11 {
                    let b = g(j, g(v, g(j, unit(a))));
                    let sign = if (5..10).contains(&j) { -1 } else { 1 };
                    w = sum(w, b, sign);
                    wrong = sum(wrong, b, if j == v { -sign } else { sign });
                }
                let good = sum([0; 32], g(v, unit(a)), -9);
                assert_eq!(w, good);
                assert_ne!(wrong, good);
                n += 1;
            }
        }
        println!("{n} vector traces -9, {n} sign errors rejected");
    }
}
fn main() {
    spin::check()
}
