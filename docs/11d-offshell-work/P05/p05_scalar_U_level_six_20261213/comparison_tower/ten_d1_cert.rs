mod x {
    include!("ten_sparse.rs");
    pub fn run() {
        let mut cut = 0;
        let mut n = 0;
        for line in include_str!("ten_tight5311.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
        {
            n += 1;
            let k = nums(line);
            if k[0] != 104 {
                println!("{line}");
                continue;
            }
            let a = data();
            for &i in &k {
                let b = |j| i64::from(i == j);
                for (w, row) in &a.rows {
                    if w[0] >= 14 {
                        let expected = match *w {
                            [16, 0, 0, 0, 0] => b(104),
                            [15, 1, 1, 1, 1] => b(104) + b(77),
                            [14, 0, 0, 0, 0] => -b(104) + b(77) - b(45) + b(44),
                            [14, 2, 0, 0, 0] => b(77) + b(45) - b(44),
                            [14, 2, 2, 0, 0] => b(104) + b(77) - b(45) + b(44),
                            [14, 2, 2, 2, 0] => b(104) + b(77) + b(45),
                            [14, 2, 2, 2, 2] => b(77),
                            _ => 0,
                        };
                        assert_eq!(row[i as usize], expected, "i={i} weight={w:?}");
                    }
                }
            }
            if k[4] != 15 {
                println!("{line}");
                continue;
            }
            let rays = nums(
                include_str!("ten_seven_rank.log")
                    .lines()
                    .find(|s| s.starts_with(&format!("list {k:?} ")))
                    .unwrap(),
            );
            let r: Vec<_> = rays[7..]
                .chunks_exact(7)
                .inspect(|z| assert!(z[1] + z[2] >= z[3]))
                .filter(|z| z[1] + z[2] == z[3])
                .collect();
            assert!(r.iter().all(|z| z[0] + z[1] > 0));
            let mut pts = vec![];
            for c in 1..=2 {
                let m = |i: usize| {
                    r.iter()
                        .map(|z| z[i] * (1 + c) / (z[0] + z[1]))
                        .max()
                        .unwrap()
                };
                println!("c={c} bounds {:?}", [m(2), m(4), m(5), m(6)]);
                for a in 1..=m(2) {
                    for b in 1..=m(4) {
                        for d in 1..=m(5) {
                            for e in 1..=m(6) {
                                pts.push([1, c, a, a + c, b, d, e]);
                            }
                        }
                    }
                }
            }
            println!("box {}", pts.len());
            let bank = include_str!("ten_d1_point.log")
                .lines()
                .filter(|s| s.starts_with("price ["))
                .map(nums)
                .collect::<Vec<_>>();
            let dot = |v: &[i64], z: &[i64]| (0..7).map(|i| v[i] * z[i]).sum::<i64>();
            assert_eq!(pts.len(), 102);
            assert!(!r.is_empty());
            for v in &bank {
                assert_eq!(v.len(), 7);
                assert!(r.iter().all(|z| dot(v, z) >= 0));
            }
            while !pts.is_empty() {
                let old = pts.len();
                let v = bank
                    .iter()
                    .max_by_key(|v| pts.iter().filter(|p| dot(v, &p[..]) < 0).count())
                    .unwrap();
                pts.retain(|p| dot(v, p) >= 0);
                assert!(pts.len() < old);
                println!("certificate {v:?} remains {}", pts.len());
            }
            println!("cut {k:?}");
            cut += 1;
        }
        assert_eq!((n, cut), (22, 1));
        println!("pending count {}", n - cut)
    }
}
fn main() {
    x::run()
}
