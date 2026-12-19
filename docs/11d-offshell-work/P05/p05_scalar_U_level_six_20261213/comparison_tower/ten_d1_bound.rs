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
                            [14, 4, 0, 0, 0] => b(44),
                            [14, 4, 2, 0, 0] | [14, 4, 2, 2, 0] => b(45),
                            [14, 4, 2, 2, 2] => b(44) + b(45),
                            [14, 4, 4, 0, 0] | [14, 4, 4, 2, 0] => b(44),
                            [14, 4, 4, 2, 2] | [14, 4, 4, 4, 0] => b(45),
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
            for budget in 1..=10i64 {
                for u in -budget..=budget {
                    for v in -(budget - u.abs())..=budget - u.abs() {
                        let rem = budget - u.abs() - v.abs();
                        for w in -rem..=rem {
                            for y in [rem - w.abs(), w.abs() - rem] {
                                let l = |z: &[i64]| u * z[2] + v * z[4] + w * z[5] + y * z[6];
                                for a in -40..=40 {
                                    let b = r
                                        .iter()
                                        .filter(|z| z[1] > 0)
                                        .map(|z| (l(z) - a * z[0]).div_euclid(z[1]))
                                        .min()
                                        .unwrap();
                                    if r.iter().any(|z| l(z) < a * z[0] + b * z[1]) {
                                        continue;
                                    }
                                    let old = pts.len();
                                    pts.retain(|z| l(z) >= a * z[0] + b * z[1]);
                                    if pts.len() < old {
                                        println!(
                                            "{:?} >= {:?} left {}",
                                            [u, v, w, y],
                                            [a, b],
                                            pts.len()
                                        );
                                    }
                                    if pts.is_empty() {
                                        break;
                                    }
                                }
                                if pts.is_empty() {
                                    break;
                                }
                            }
                            if pts.is_empty() {
                                break;
                            }
                        }
                        if pts.is_empty() {
                            break;
                        }
                    }
                    if pts.is_empty() {
                        break;
                    }
                }
                if pts.is_empty() {
                    break;
                }
            }
            assert!(pts.is_empty(), "{:?}", pts.first());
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
