mod a {
    include!("ten_sparse.rs");
    pub fn run() {
        let data = data();
        let mut todo: Set<_> = include_str!("ten_z_sets_check.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
            .map(nums)
            .collect();
        let mut marks = 0;
        for s in include_str!("ten_dual_budget.log")
            .lines()
            .filter(|s| s.starts_with("pending [") || s.starts_with("dual ["))
        {
            let key = nums(s);
            assert!(todo.remove(&key));
            if !s.starts_with("dual [") {
                continue;
            }
            let m = data.keys[key[0] as usize][0] + 8;
            assert!([14, 16].contains(&m));
            for (j, &i) in key.iter().enumerate() {
                let mut r = [0; 2];
                for (&w, a) in &data.rows {
                    let v = a[i as usize];
                    if v == 0 || w[0] < m - 2 {
                        continue;
                    }
                    let q = &w[1..];
                    match m - w[0] {
                        0 => {
                            if q == [2, 0, 0, 0] {
                                assert_eq!(j, 0);
                                r[0] += 2 * v
                            } else {
                                assert_eq!(q, [0; 4]);
                                r[0] += v
                            }
                        }
                        1 => {
                            assert!(q == [1; 4] || q == [3, 1, 1, 1]);
                            r[0] -= 2 * v;
                            if q[0] == 3 {
                                r[1] -= 2 * v;
                            }
                        }
                        2 => {
                            if q == [2, 2, 2, 0] || q == [2; 4] {
                                r[0] += v;
                            } else if q == [4, 2, 0, 0] || q == [4, 2, 2, 0] {
                                r[1] += v;
                            }
                        }
                        _ => panic!(),
                    }
                }
                assert_eq!(r, [0, 0]);
            }
            assert_eq!(data.rows[&[m, 2, 0, 0, 0]][key[0] as usize], 1);
            marks += 1;
            println!("{key:?} both differences identically zero, vector count x0");
        }
        assert_eq!(marks, 9);
        assert!(todo.is_empty());
        for (part, deg, expected) in [
            ("G3", 3, 962),
            ("G4", 4, 852),
            ("H2", 2, 742),
            ("H3", 1, 742),
        ] {
            let p = format!("case {deg} [");
            let mut seen = Set::new();
            let mut count = 0;
            for l in include_str!("ten_dual_fock.log")
                .lines()
                .filter(|s| s.starts_with(&p))
            {
                let v = nums(l);
                assert!(seen.insert(v[1..5].to_vec()));
                assert_eq!(
                    v[6] - v[5],
                    if deg < 3 {
                        nums(
                            include_str!("ten_dual_fock.log")
                                .lines()
                                .find(|a| a.starts_with(&format!("case 3 {:?} ", &v[1..5])))
                                .unwrap(),
                        )[5] - v[6]
                    } else {
                        0
                    }
                );
                count += v[5];
            }
            assert_eq!(count, expected);
            assert_eq!(seen.len(), 12);
            let t = format!("{part} full rank {expected}, 12 anti-dominant blocks, zero-axis 110");
            assert_eq!(
                include_str!("ten_dual_audit.log")
                    .lines()
                    .chain(include_str!("ten_dual_finish.log").lines())
                    .filter(|&l| l == t)
                    .count(),
                1
            );
        }
        println!("all four two-letter tests consistent; {marks} excluded without cone weights; 100 pending")
    }
}
fn main() {
    a::run()
}
