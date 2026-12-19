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
            let mut seen = Set::new();
            for pt in pts {
                let mut v = [0i64; 7];
                let dot = |v: [i64; 7], z: &[i64]| (0..7).map(|i| v[i] * z[i]).sum::<i64>();
                let mut ok = false;
                for _ in 0..20000 {
                    if dot(v, &pt) >= 0 {
                        v = std::array::from_fn(|i| v[i] - pt[i]);
                    }
                    let mut hit = false;
                    for z in &r {
                        if dot(v, z) < 0 {
                            v = std::array::from_fn(|i| v[i] + z[i]);
                            hit = true;
                        }
                    }
                    if !hit && dot(v, &pt) < 0 {
                        ok = true;
                        break;
                    }
                }
                if !ok {
                    println!("unresolved {pt:?}");
                    continue;
                }
                assert!(r.iter().all(|z| dot(v, z) >= 0));
                assert!(dot(v, &pt) < 0);
                seen.insert(v);
            }
            for z in seen {
                println!("price {z:?}");
            }
        }
    }
}
fn main() {
    x::run()
}
