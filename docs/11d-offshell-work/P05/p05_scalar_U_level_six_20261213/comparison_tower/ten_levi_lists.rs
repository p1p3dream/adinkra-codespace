mod f {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut n = [0; 6];
        let mut visited = Set::new();
        for l in include_str!("ten_levi_join.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
        {
            let k = nums(l);
            assert!(visited.insert(k.clone()));
            let j = match k[0] {
                42 => 0,
                27 => 1,
                77 if k[1] == 45 => 2,
                104 => 3,
                _ => 4,
            };
            n[j] += 1;
            if j < 4 {
                let h = a.keys[k[0] as usize][0] + 8;
                for &i in &k {
                    for (&w, c) in &a.rows {
                        if w[0] < h - i64::from(j == 2) {
                            continue;
                        }
                        let b = |r| i64::from(i == r);
                        if w[0] >= h {
                            let mut top = [0; 5];
                            top[0] = h;
                            if j == 1 || j == 2 {
                                top[1..].fill(1)
                            }
                            assert_eq!(c[i as usize], if w == top { b(k[0]) } else { 0 });
                        } else {
                            let mut test = 0;
                            for p in 0..5 {
                                let mut z = [0; 5];
                                z[0] = h - 1;
                                z[1..1 + p].fill(2);
                                if z == w {
                                    test = b(77)
                                        + [
                                            b(42) - b(43) + b(44) - b(45),
                                            b(43) - b(44) + b(45),
                                            b(44) - b(45),
                                            b(45),
                                            0,
                                        ][p]
                                }
                            }
                            assert_eq!(c[i as usize], test);
                        }
                    }
                }
            }
            if j < 2 {
                println!("head {k:?}");
                continue;
            }
            if j == 2 {
                assert!(!k.contains(&42) || !k.contains(&43));
                if k == [77, 45, 44, 43, 15, 14, 9] {
                    let v = nums(
                        include_str!("ten_seven_rank.log")
                            .lines()
                            .find(|s| s.starts_with(&format!("list {k:?} ")))
                            .unwrap()
                            .split_once(']')
                            .unwrap()
                            .1,
                    );
                    let mut eq = 0;
                    for r in v.chunks_exact(7) {
                        assert!(r[0] > 0 && r[0] >= r[6]);
                        if r[0] == r[6] {
                            eq += 1;
                            let u = r[0] + r[1] - r[2] + r[3];
                            assert!(u >= 0 && (u > 0 || r[3] == 0));
                        }
                    }
                    assert_eq!(v.len(), 224);
                    assert_eq!(eq, 5);
                    println!("tight {k:?} {eq}/32");
                    n[5] += 1;
                    continue;
                }
            }
            println!("pending {k:?}");
        }
        assert_eq!(visited.len(), 48);
        println!("classes {n:?} pending {}", 48 - n[0] - n[1] - n[5]);
    }
}
fn main() {
    f::run()
}
