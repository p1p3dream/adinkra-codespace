mod f {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut rest = Set::new();
        let mut done = vec![];
        let g = include_str!("ten_flip77_z.log").lines().last().unwrap();
        let v = nums(g);
        assert_eq!(v.len(), 17);
        assert_eq!(v[5] * v[10] - v[6] * v[9], -4704);
        assert_eq!((v[1], v[2]), (-7, -21));
        assert!(include_str!("ten_z77_dual.log")
            .contains("head [3, 3, 3, 3] Z terms 24 first Some((32232, [0, 2, -2, 0]))"));
        assert!(include_str!("ten_77_v3.log").contains("swap [[1, -3], [-3, -3]]"));
        assert!(include_str!("ten_77_high.log").contains("F3 total 1771/1772"));
        assert!(include_str!("ten_77_frame.log").contains("combined 3139/3140"));
        assert!(include_str!("ten_r03_exact.log").contains("roots [12, 5] masks 1081 failed 0"));
        for k in include_str!("ten_third104.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
            .map(nums)
        {
            if k[0] != 77 {
                assert!(rest.insert(k.clone()));
                println!("pending {k:?}");
                continue;
            }
            for &i in &k {
                let b = |j| i64::from(i == j);
                let m = |w: W| a.rows[&w][i as usize];
                let (t, h, d) = (b(77), b(45), b(29) - b(30) - b(28));
                let u1 = m([14, 2, 0, 0, 0]);
                let e3 = m([14, 2, 2, 2, 0]) - 2 * t;
                let e4 = m([14, 2, 2, 2, 2]) - t;
                assert_eq!(e3 + e4, h - t);
                let s = m([13, 1, 1, 1, 1]) + t;
                let z = m([13, 3, 1, 1, 1]) + t;
                assert_eq!(s + u1 - (3 * t + t + e3 + e4), d);
                assert_eq!(z - (2 * t + t + t + e3 + e4), -d);
                assert_eq!(m([12, 0, 0, 0, 0]), h - t + d - b(46));
                if !k.contains(&46) {
                    assert_eq!(m([13, 3, 3, 3, 1]), t + h + b(30));
                }
            }
            if k.contains(&46) {
                assert!(k.contains(&29) && !k.contains(&30) && !k.contains(&28));
                println!("cut {k:?} delta>0");
            } else {
                assert_eq!(k, [77, 45, 44, 30, 29, 28, 20]);
                println!("cut {k:?} e=0 singlet or e>0 high");
            }
            done.push(k);
        }
        assert_eq!((done.len(), rest.len()), (2, 10));
        println!("pending count {}", rest.len());
    }
}
fn main() {
    f::run()
}
