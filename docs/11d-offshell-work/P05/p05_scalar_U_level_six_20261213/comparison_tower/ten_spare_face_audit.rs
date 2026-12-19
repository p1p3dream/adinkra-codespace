mod audit {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut left: Set<_> = include_str!("ten_tilt.log")
            .lines()
            .filter(|s| s.starts_with("pending "))
            .map(nums)
            .collect();
        assert_eq!(left.len(), 138);
        let mut hits = [0usize; 2];
        for l in include_str!("ten_scalar_spares.log").lines().take(138) {
            let ids = nums(l.split_once(']').unwrap().0);
            assert!(left.remove(&ids));
            if l.starts_with("pending") {
                continue;
            }
            let m = if ids[0] == 42 {
                14
            } else {
                assert_eq!(ids[0], 104);
                16
            };
            let hook = ids[1] == if m == 14 { 28 } else { 78 };
            if !hook {
                assert_eq!(&ids[..4], &[104, 77, 45, 44]);
            }
            let mut nr = 0;
            for j in 0..7 {
                let k = ids[j] as usize;
                let get = |h: i64, w: [i64; 4]| {
                    a.rows.get(&[h, w[0], w[1], w[2], w[3]]).map_or(0, |c| c[k])
                };
                let d = i64::from(j == 0);
                let z = i64::from(hook && j == 1);
                let c = i64::from(j == 1 + usize::from(hook)) - z;
                assert_eq!(get(m, [0; 4]), d);
                assert!(a.cap[ids[0] as usize] < 16);
                assert_eq!(get(m - 1, [1; 4]), d + c);
                assert_eq!(get(m - 1, [3, 1, 1, 1]), z);
                for (&w, col) in &a.rows {
                    if col[k] != 0 && w[0] >= m - 1 {
                        assert!(
                            w == [m, 0, 0, 0, 0]
                                || w == [m - 1, 1, 1, 1, 1]
                                || w == [m - 1, 3, 1, 1, 1]
                        );
                    }
                }
                assert_eq!(get(m - 2, [2; 4]), c + z);
                if hook {
                    for h in [[4, 0, 0, 0], [4, 2, 0, 0], [4, 2, 2, 0], [4, 2, 2, 2]] {
                        assert_eq!(get(m - 2, h), z);
                    }
                } else {
                    let v = get(m - 2, [2, 0, 0, 0]);
                    let g = get(m - 2, [2, 2, 0, 0]) - 3 * d;
                    let b = get(m - 2, [0; 4]) - d;
                    assert_eq!(g, b);
                    assert_eq!(v + g, 2 * (c - d));
                }
            }
            if !hook {
                let s = include_str!("ten_seven_rank.log")
                    .lines()
                    .find(|l| l.starts_with(&format!("list {ids:?} ")))
                    .unwrap();
                let rays = nums(s.split_once(']').unwrap().1);
                for x in rays.chunks(7) {
                    let u1: i64 = ids
                        .iter()
                        .zip(x)
                        .map(|(&k, &q)| a.rows[&[14, 2, 0, 0, 0]][k as usize] * q)
                        .sum();
                    assert!(u1 >= x[0]);
                    nr += 1;
                }
                assert!(nr > 0);
            }
            hits[usize::from(!hook)] += 1;
            println!("{ids:?} hook={hook} checked rays={nr}");
        }
        assert!(left.is_empty());
        assert_eq!(hits, [14, 4]);
        println!("14 tight hooks, 4 positive vectors, 120 pending");
    }
}
fn main() {
    audit::run()
}
