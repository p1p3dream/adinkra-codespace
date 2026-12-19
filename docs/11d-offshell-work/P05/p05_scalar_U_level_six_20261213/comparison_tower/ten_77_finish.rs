mod x {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut n = 0;
        let mut cut = 0;
        for k in include_str!("ten_g4_lists.log")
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
                assert_eq!(s + z + u(1), 6 * t + b(45));
                assert_eq!(s + u(1), 3 * t + b(29) - b(30) - b(28));
            }
            if k.contains(&46) {
                assert!(!k.contains(&30));
                println!("cut {k:?} spare");
            } else {
                assert_eq!(k, [77, 45, 44, 30, 29, 28, 20]);
                let r = nums(
                    include_str!("ten_seven_rank.log")
                        .lines()
                        .find(|s| s.starts_with(&format!("list {k:?} ")))
                        .unwrap(),
                );
                let mut eq = 0;
                for z in r[7..].chunks_exact(7) {
                    assert!(z[1] >= z[0]);
                    if z[1] == z[0] {
                        eq += 1;
                        assert!(z[4] <= z[3] + z[5]);
                    }
                }
                println!("cut {k:?} {} rays eq {eq}", r.len() / 7 - 1);
            }
            cut += 1;
        }
        assert_eq!((n, cut), (14, 2));
        println!("pending count 12");
    }
}
fn main() {
    x::run()
}
