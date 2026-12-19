mod cert {
    include!("ten_sparse.rs");

    type P = [i128; 7];
    fn rays(l: &str) -> Vec<P> {
        nums(l.split_once(']').unwrap().1)
            .chunks(7)
            .map(|x| std::array::from_fn(|i| i128::from(x[i])))
            .collect()
    }
    fn id(l: &str) -> [usize; 7] {
        let v = nums(l.split(']').next().unwrap());
        assert_eq!(v.len(), 7);
        std::array::from_fn(|i| v[i] as usize)
    }

    pub fn run() {
        let a = data();
        let rank: M<_, _> = include_str!("ten_seven_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
            .map(|s| (id(s), s))
            .collect();
        let mut left: Set<_> = include_str!("ten_seven_hit.log")
            .lines()
            .filter(|l| l.starts_with("pending "))
            .map(id)
            .collect();
        assert_eq!(left.len(), 194);
        let mut tally = M::new();
        let mut open = 0;
        for l in include_str!("ten_seven_signed.log").lines().take(194) {
            let key = id(l);
            assert!(left.remove(&key));
            if l.starts_with("pending ") {
                open += 1;
                continue;
            }
            let m = a.keys[key[0]][0] + 8;
            let mut active = false;
            for x in rays(rank[&key]) {
                let val = |w: W| {
                    a.rows.get(&w).map_or(0, |c| {
                        key.iter()
                            .zip(x)
                            .map(|(&i, z)| i128::from(c[i]) * z)
                            .sum::<i128>()
                    })
                };
                let d = x[0];
                assert!(d >= 0);
                if m == 14 {
                    assert_eq!(key, [42, 28, 27, 15, 14, 9, 1]);
                    assert!(a
                        .rows
                        .keys()
                        .all(|&w| w[0] < m || w == [m, 0, 0, 0, 0] || val(w) == 0));
                    assert_eq!(val([m, 0, 0, 0, 0]), d);
                    let c = val([12, 0, 0, 0, 0]);
                    assert!(100 * d + 37 * (c - d) <= 11 * x[6]);
                    assert!(100 > 11 * a.cap[1]);
                    active |= d > 0;
                    continue;
                }
                assert!(m == 13 || m == 15);
                assert_eq!(val([m, 1, 1, 1, 1]), d);
                assert!(a.rows.keys().all(|&w| w[0] < m - 1
                    || w[0] == m - 1 && w[1] <= 2
                    || w == [m, 1, 1, 1, 1]
                    || val(w) == 0));
                let [i, j, k, z, g] = [0usize, 1, 2, 3, 4].map(|t| {
                    val(std::array::from_fn(|a| {
                        if a == 0 {
                            m - 1
                        } else if a <= t {
                            2
                        } else {
                            0
                        }
                    }))
                });
                assert_eq!((i, j + k, g), (k, 2 * d, d));
                assert!(j >= 0);
                let q = val([m - 2, 3, 3, 1, 1]);
                assert!(q <= z + 2 * d + j);
                active |= d > 0;
            }
            assert!(active);
            *tally.entry(m).or_insert(0) += 1;
        }
        assert!(left.is_empty());
        assert_eq!(open, 175);
        println!(
            "independent layer bounds {tally:?} cap {} remain {open}",
            a.cap[1]
        );
    }
}
fn main() {
    cert::run()
}
