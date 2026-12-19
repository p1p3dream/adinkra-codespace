mod a {
    include!("ten_sparse.rs");
    pub fn verify() {
        let a = data();
        let mut n = [0usize; 3];
        for s in include_str!("ten_axis_exact.log")
            .lines()
            .filter(|s| s.starts_with("pending "))
        {
            let list = nums(s);
            let l: Vec<_> = list.iter().map(|&i| i as usize).collect();
            match l[..] {
                [45, 44, 29, 28, 20, 9 | 11 | 19] => {
                    for (w, c) in &a.rows {
                        let h = w[0] + w[1] + w[2];
                        if h >= 23 {
                            for &i in &l {
                                assert_eq!(
                                    c[i],
                                    i64::from(i == 29 && *w == [9, 7, 7, 1, 1]),
                                    "{w:?} {i}"
                                );
                            }
                        }
                    }
                    assert_eq!(a.rows[&[9, 7, 7, 1, 1]][29], 1);
                    for &i in &l {
                        let t = i64::from(i == 29);
                        assert_eq!(a.rows[&[10, 6, 6, 2, 2]][i], t);
                        assert_eq!(
                            a.rows[&[8, 8, 6, 0, 0]][i] + a.rows[&[8, 8, 6, 2, 0]][i],
                            2 * t
                        );
                    }
                    n[0] += 1;
                    println!("height 23 three kernels {l:?}");
                }
                [45, 44, 43, 28, 27, 8 | 18] => {
                    n[1] += 1;
                    println!("fixed q overlap {l:?}");
                }
                [45, 44, 28, 27, 19, 18] => {
                    n[2] += 1;
                    println!("pending {l:?} with x19=x18=x45=x44");
                }
                _ => panic!(),
            }
        }
        assert_eq!(n, [3, 2, 1]);
        let mut seen = Set::new();
        for line in include_str!("ten_smalljet.log")
            .lines()
            .filter(|s| s.starts_with("n=12 "))
        {
            let m = u32::from_str_radix(line.split_whitespace().nth(2).unwrap(), 2).unwrap();
            let r = nums(line);
            assert!(seen.insert(m));
            if (m & 28).count_ones() >= 2 {
                assert!(r[3] > 0 || r[4] > 0);
            }
        }
        assert_eq!(seen, (1..63).collect());
        let s = nums(include_str!("ten_small_read.log").lines().next().unwrap());
        let mut p = [0; 2];
        for row in s.chunks(3) {
            let (u, j, x) = (row[0], row[1] % 12, row[2]);
            if (u % 4) ^ (j % 4) == 1 {
                p[(row[1] / 12) as usize] +=
                    x * match (u / 4, j / 4) {
                        (0, 2) => 1,
                        (2, 0) => -1,
                        _ => 0,
                    } * if u % 2 == 0 { 1 } else { -1 };
            }
        }
        assert_eq!(p, [4, 20]);
        println!("62 masks; plane projection {p:?}");
        let direct: Vec<_> = include_str!("ten_plane_verify.log").lines().collect();
        assert_eq!(direct.len(), 10);
        for (i, id) in [0, 6, 4, 3, 5].iter().enumerate() {
            assert_eq!(nums(direct[2 * i])[0], *id);
            assert!(direct[2 * i + 1].starts_with("integer contradiction"));
            assert_eq!(nums(direct[2 * i + 1])[2].abs(), 1);
        }
        println!("five direct integer contradictions; six supports = {n:?}");
    }
}
fn main() {
    a::verify()
}
