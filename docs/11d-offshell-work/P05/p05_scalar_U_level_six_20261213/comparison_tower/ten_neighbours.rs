mod review {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut seen = Set::new();
        let mut tally = [0; 4];
        for l in include_str!("ten_sum23.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
        {
            let k: [usize; 6] = std::array::from_fn(|j| nums(l)[j] as usize);
            assert!(seen.insert(k));
            let h = a.keys[k[0]][0] + 8;
            let code = match k[0] {
                22 => 0,
                43 => 1,
                28 | 78 => 2,
                _ => 3,
            };
            tally[code] += 1;
            if code == 3 {
                println!("pending {k:?}");
                continue;
            }
            let v = nums(
                include_str!("ten_six_hook.log")
                    .lines()
                    .find(|s| s.starts_with(&format!("open {k:?} ")))
                    .unwrap(),
            );
            assert!(v.len() > 6 && v.len() % 6 == 0);
            let mut support = [false; 6];
            let mut reason = "";
            for x in v[6..].chunks_exact(6) {
                for j in 0..6 {
                    assert!(x[j] >= 0);
                    support[j] |= x[j] > 0;
                }
                let mut top = M::new();
                let mut descent = M::new();
                for (w, row) in &a.rows {
                    if w[0] < h - 1 {
                        continue;
                    }
                    let c: i64 = (0..6).map(|j| x[j] * row[k[j]]).sum();
                    if c == 0 {
                        continue;
                    }
                    assert!(w[0] <= h);
                    let n = w[1..].iter().fold(0, |r, x| r * 10 + x);
                    if w[0] == h {
                        top.insert(n, c);
                    } else {
                        descent.insert(n, c);
                    }
                }
                let u = |i: i64| descent.get(&i).copied().unwrap_or(0);
                let t = x[0];
                let mut want = M::new();
                match k[0] {
                    22 => {
                        want.insert(4420, t);
                        let mut dd = [0; 6];
                        if k[4] == 9 {
                            dd[0] = x[4];
                        } else if k[4] == 11 {
                            dd[0] = x[4];
                            dd[1] = -x[4];
                        }
                        assert_eq!([3311, 3331, 5311, 5331, 5511, 5531].map(|i| u(i) - t), dd);
                        reason = "moment path";
                    }
                    43 => {
                        want.insert(2000, t);
                        assert_eq!(u(3111), t);
                        reason = "vector";
                    }
                    28 | 78 => {
                        want.insert(3111, t);
                        let g = [2000, 2200, 2220, 2222].map(|i| u(i) - t);
                        let h = [4000, 4200, 4220, 4222].map(|i| u(i) - t);
                        match (k[0], k[2]) {
                            (28, 16) => {
                                let s = x[1] - t;
                                want.insert(1111, s);
                                assert_eq!(h, [0; 4]);
                                assert_eq!(g[2] + g[3], 2 * s);
                                reason = "mixed G3 G4 equality";
                            }
                            (28, 17) => {
                                assert_eq!(g[1..], [0; 3]);
                                assert_eq!(h[1..], [0; 3]);
                                reason = "G1 H1 only";
                            }
                            (28, 18) => {
                                assert_eq!(g, [0; 4]);
                                assert_eq!(h, [0, t, 0, 0]);
                                reason = "H2 only";
                            }
                            (28, 21) => {
                                assert_eq!(g[0] + h[0], -x[5]);
                                reason = "G1 H1 deficit x14";
                            }
                            (78, 48) => {
                                assert_eq!(g[0] + h[0], -t);
                                reason = "G1 H1 deficit x78";
                            }
                            _ => panic!(),
                        }
                    }
                    _ => panic!(),
                }
                want.retain(|_, y| *y != 0);
                assert_eq!(top, want, "{k:?} {x:?}");
            }
            assert_eq!(support, [true; 6]);
            println!("cut {k:?} rays {} {reason}", v.len() / 6 - 1);
        }
        assert_eq!(tally, [3, 1, 5, 22]);
        println!("path vector Z pending {tally:?}");
    }
}
fn main() {
    review::run()
}
