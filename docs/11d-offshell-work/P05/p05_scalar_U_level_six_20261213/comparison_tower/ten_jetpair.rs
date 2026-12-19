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
        let mut rows = vec![];
        for x in [0, 1, 3, 7, 15, 31usize] {
            let mut a = [[0i128; 9]; 32];
            for i in 0..2048usize {
                let col = match (i.count_ones(), i >> 10) {
                    (0, 0) => 0,
                    (2, 1) => 1,
                    (3, 1) => 2,
                    (3, 0) => 3,
                    (4, 1) => 4,
                    (4, 0) => 5,
                    (2, 0) => 6,
                    (5, 1) => 7,
                    _ => continue,
                };
                let eps = if (i & 992).count_ones() % 2 == 0 {
                    1
                } else {
                    -1
                };
                for (s, t) in [(0, x), (x, 0)] {
                    let m = vol(unit(s), i);
                    let u = m.iter().position(|&c| c != 0).unwrap();
                    a[u][col] +=
                        (eps * m[u] * pair(unit(t), vol(unit(u ^ x ^ 31), i ^ 1024))) as i128;
                }
            }
            for r in &mut a {
                r[8] = 2 * pair(unit(0), g(10, unit(x))) as i128;
            }
            rows.extend_from_slice(&a);
        }
        println!("two rows {:?} {:?}", rows[0], rows[160]);
        rows.push([11, 110, -495, 1320, -1320, 2310, -495, 2310, -36]);
        let mut k = 0;
        let mut piv = vec![];
        fn gcd(mut x: i128, mut y: i128) -> i128 {
            while y != 0 {
                (x, y) = (y, x % y);
            }
            x.abs()
        }
        for j in 0..9 {
            if let Some(i) = (k..rows.len()).find(|&i| rows[i][j] != 0) {
                rows.swap(k, i);
                piv.push(j);
                for h in 0..rows.len() {
                    if h != k && rows[h][j] != 0 {
                        let (l, r) = (rows[k][j], rows[h][j]);
                        for u in 0..9 {
                            rows[h][u] = rows[h][u] * l - rows[k][u] * r;
                        }
                        let d = rows[h].iter().copied().fold(0, gcd).max(1);
                        for e in &mut rows[h] {
                            *e /= d;
                        }
                    }
                }
                k += 1;
            }
        }
        println!("{piv:?} {:?}", &rows[..k]);
    }
}
fn main() {
    spin::check();
}
