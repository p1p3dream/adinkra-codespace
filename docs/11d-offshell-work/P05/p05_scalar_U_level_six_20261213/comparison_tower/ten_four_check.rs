mod audit {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let pairs = [
            ([1, 1, 1, 1], 2),
            ([3, 1, 1, 1], 4),
            ([3, 3, 1, 1], 4),
            ([5, 1, 1, 1], 2),
            ([3, 3, 3, 1], 2),
        ];
        let out = [[2, 2, 0, 0], [2, 2, 2, 0], [4, 2, 0, 0], [4, 2, 2, 0]];
        for (w, p) in pairs {
            let s: Vec<_> = out
                .iter()
                .filter(|t| w.iter().zip(t.iter()).all(|(a, b)| i32::abs(a - b) == 1))
                .collect();
            assert_eq!(s.len(), p);
            assert!(s.chunks(2).all(|x| x[0]
                .iter()
                .zip(x[1])
                .map(|(a, b)| i32::abs(a - b))
                .sum::<i32>()
                == 2));
            println!("feed {w:?} {s:?}");
        }
        let mut keys = Set::new();
        let mut n = 0;
        let mut prior = 0;
        for k in include_str!("ten_z_sets_check.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
            .map(nums)
        {
            assert!(keys.insert(k.clone()));
            let closed = include_str!("ten_four_price.log")
                .lines()
                .any(|x| x.starts_with(&format!("closed {k:?} ")));
            if ![43, 105].contains(&k[0]) {
                assert!(!closed);
                println!("pending {k:?}");
                continue;
            }
            prior += usize::from(closed);
            let m = a.keys[k[0] as usize][0] + 8;
            assert!([14, 16].contains(&m));
            for (j, &i) in k.iter().enumerate() {
                let mut sum = 0;
                let mut vec = 0;
                for (&w, row) in &a.rows {
                    let v = row[i as usize];
                    if v == 0 || w[0] < m - 2 {
                        continue;
                    }
                    let y: [i32; 4] = std::array::from_fn(|h| w[h + 1] as i32);
                    if w[0] == m - 2 {
                        if out.contains(&y) {
                            sum += v;
                        }
                    } else if w[0] == m - 1 {
                        sum -= v * pairs.iter().find(|(w, _)| *w == y).unwrap().1 as i64;
                    } else {
                        assert_eq!(w[0], m);
                        match y {
                            [2, 0, 0, 0] => {
                                vec += v;
                                sum += v
                            }
                            [0, 0, 0, 0] => {}
                            _ => panic!(),
                        }
                    }
                }
                assert_eq!(vec, i64::from(j == 0));
                assert_eq!(sum, -vec);
            }
            n += 1;
            println!("closed {k:?} short x0");
        }
        assert_eq!((keys.len(), prior, n), (109, 23, 24));
        println!("24 verified, 85 pending");
    }
}
fn main() {
    audit::run()
}
