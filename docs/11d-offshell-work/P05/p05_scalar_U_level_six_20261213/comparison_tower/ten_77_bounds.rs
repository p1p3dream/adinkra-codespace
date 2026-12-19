mod x {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut n = 0;
        let mut cut = 0;
        for k in include_str!("ten_third104.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
            .map(nums)
        {
            n += 1;
            if k[0] != 77 {
                println!("pending {k:?}");
                continue;
            }
            for &i in &k {
                let b = |j| i64::from(i == j);
                let m = |w: W| a.rows[&w][i as usize];
                for (w, r) in &a.rows {
                    if w[0] >= 15 && *w != [15, 1, 1, 1, 1] {
                        assert_eq!(r[i as usize], 0)
                    }
                }
                let t = b(77);
                assert_eq!(m([15, 1, 1, 1, 1]), t);
                let u = |j: usize| {
                    let mut w = [14, 0, 0, 0, 0];
                    w[1..j + 1].fill(2);
                    m(w)
                };
                assert_eq!(u(1) + u(2), 2 * t);
                assert_eq!(u(1) + u(0), 2 * t);
                assert_eq!(u(1), t - b(46) + b(45) - b(44));
                assert_eq!(u(3), t + b(45) - b(46));
                assert_eq!(u(4), t + b(46));
                let s = m([13, 1, 1, 1, 1]) + t;
                let z = m([13, 3, 1, 1, 1]) + t;
                assert_eq!(s + z + u(1), 6 * t + 2 * b(45));
                assert_eq!(s + u(1), 3 * t + b(45) + b(29) - b(30) - b(28));
                println!(
                    "i {i} layers {:?}",
                    (0..=4)
                        .map(|j| {
                            let mut w = [13, 1, 1, 1, 1];
                            w[1..j + 1].fill(3);
                            m(w) + if j <= 1 { t } else { 0 }
                        })
                        .collect::<Vec<_>>()
                );
            }
            println!("bounded {k:?}");
            cut += 1;
        }
        assert_eq!((n, cut), (12, 2));
        println!("pending count 12");
    }
}
fn main() {
    x::run()
}
