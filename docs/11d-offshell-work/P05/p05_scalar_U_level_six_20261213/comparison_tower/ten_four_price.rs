mod p {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut hits = 0;
        let mut seen = Set::new();
        let mut cols = Set::new();
        for k in include_str!("ten_z_sets_check.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
            .map(nums)
        {
            assert!(seen.insert(k.clone()));
            if k[0] != 43 && k[0] != 105 {
                println!("pending {k:?}");
                continue;
            }
            let m = a.keys[k[0] as usize][0] + 8;
            let mut diff = vec![];
            assert!(m == 14 || m == 16);
            for (j, &i) in k.iter().enumerate() {
                let mut r = [0i64; 9];
                let mut feeders = vec![];
                for (&w, row) in &a.rows {
                    let v = row[i as usize];
                    if v == 0 || w[0] < m - 2 {
                        continue;
                    }
                    let x = &w[1..];
                    match m - w[0] {
                        0 => match x {
                            [0, 0, 0, 0] => r[0] += v,
                            [2, 0, 0, 0] => r[1] += v,
                            _ => panic!("{w:?}"),
                        },
                        1 => {
                            let has =
                                |b: [i64; 4]| x.iter().zip(b).all(|(&i, j)| (i - j).abs() == 1);
                            let b = has([2, 2, 0, 0]) && has([2, 2, 2, 0]);
                            let h = has([4, 2, 0, 0]) && has([4, 2, 2, 0]);
                            if b {
                                r[2] += v;
                            }
                            if h {
                                r[3] += v;
                            }
                            feeders.push((x.to_vec(), v, b, h));
                            if x == [1; 4] {
                                r[4] += v;
                            } else if x == [3, 1, 1, 1] {
                                r[5] += v;
                            }
                        }
                        2 => match x {
                            [2, 2, 0, 0] | [2, 2, 2, 0] => r[6] += v,
                            [4, 2, 0, 0] | [4, 2, 2, 0] => r[7] += v,
                            _ => {}
                        },
                        _ => panic!(),
                    }
                }
                assert_eq!(r[1], i64::from(j == 0));
                r[6] += r[1];
                r[8] = r[6] + r[7] - 2 * r[2] - 2 * r[3];
                diff.push(r[8]);
                if cols.insert((m, i)) {
                    println!("col {m} {i} {r:?} {feeders:?}")
                }
            }
            if diff[0] < 0 && diff.iter().all(|&x| x <= 0) {
                hits += 1;
                println!("closed {k:?} {diff:?}");
            } else {
                println!("open {k:?} {diff:?}");
                println!("pending {k:?}")
            }
        }
        assert_eq!(seen.len(), 109);
        println!("{hits} closed; {} pending", 109 - hits)
    }
}
fn main() {
    p::run()
}
