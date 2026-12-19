mod cert {
    include!("ten_sparse.rs");
    type P = [i128; 7];
    fn dot(x: P, y: P) -> i128 {
        x.iter().zip(y).map(|(&a, b)| a * b).sum()
    }
    fn rays(l: &str) -> Vec<P> {
        let v = nums(l.split_once(']').unwrap().1);
        assert_eq!(v.len() % 7, 0);
        assert!(!v.is_empty());
        v.chunks(7)
            .map(|x| std::array::from_fn(|i| x[i] as i128))
            .collect()
    }
    fn id(l: &str) -> [usize; 7] {
        let v = nums(l.split(']').next().unwrap());
        assert_eq!(v.len(), 7);
        std::array::from_fn(|i| v[i] as usize)
    }

    pub fn verify() {
        let a = data();
        let four: Set<_> = include_str!("ten_four_face.log")
            .lines()
            .map(|l| label(&nums(l)[2..]))
            .collect();
        assert_eq!(four.len(), 10);
        let rank: M<_, _> = include_str!("ten_seven_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
            .map(|s| (id(s), s))
            .collect();
        let mut left: Set<_> = include_str!("ten_seven_spare.log")
            .lines()
            .filter(|s| s.starts_with("pending "))
            .map(id)
            .collect();
        let mut open = 0;
        let mut tally = M::new();
        for l in include_str!("ten_seven_transfer.log").lines() {
            let key = id(l);
            assert!(left.remove(&key));
            if l.starts_with("pending ") {
                open += 1;
                continue;
            }
            assert!(l.starts_with("cert "));
            let m = a.keys[key[0]][0] + 8;
            let mut piece = l.split('"');
            let strict = nums(piece.next().unwrap().split_once(']').unwrap().1);
            let mut used = vec![];
            while let Some(tag) = piece.next() {
                let v = nums(piece.next().unwrap());
                assert!(v.len() == 1 && v[0] > 0);
                used.push((tag, i128::from(v[0])))
            }
            let mut bad = false;
            for x in rays(rank[&key]) {
                let val = |w: W| {
                    a.rows.get(&w).map_or(0, |c| {
                        key.iter()
                            .zip(x)
                            .map(|(&i, z)| i128::from(c[i]) * z)
                            .sum::<i128>()
                    })
                };
                let mut cost = 0;
                for &(tag, scale) in &used {
                    let op = tag.split_whitespace().next().unwrap();
                    let ids = nums(tag);
                    let line = if op == "cube" {
                        let t = val([10, 6, 6, 2, 0]);
                        assert!(four.iter().all(|&w| val(w) == t));
                        for &w in a.rows.keys() {
                            if w[..4].iter().sum::<i64>() >= 24 && !four.contains(&w)
                                || w[..3].iter().sum::<i64>() >= 22
                                    && ![[8, 8, 6, 0, 0], [10, 6, 6, 0, 0], [10, 6, 6, 2, 0]]
                                        .contains(&w)
                            {
                                assert_eq!(val(w), 0);
                            }
                        }
                        assert_eq!(val([11, 5, 5, 3, 1]), t);
                        val([11, 5, 5, 1, 1]) - val([10, 6, 6, 0, 0]) - 2 * t
                    } else {
                        let at = |h: i64, z: &[i64]| val([h, z[0], z[1], z[2], z[3]]);
                        let d = at(m, &[0; 4]);
                        let high = if op == "step" {
                            m
                        } else {
                            assert!(op == "pure" || op == "spare");
                            assert!(a
                                .rows
                                .keys()
                                .filter(|w| w[0] >= m && w[1..] != [0; 4])
                                .all(|&w| val(w) == 0));
                            assert!(d >= 0);
                            m - 1
                        };
                        let room = |z: &[i64]| {
                            let c = at(high - 1, z);
                            if high == m {
                                return c;
                            }
                            let g = z.iter().filter(|&&i| i == 2).count();
                            assert!(z
                                .iter()
                                .enumerate()
                                .all(|(j, &i)| i == if j < g { 2 } else { 0 }));
                            c + [-1, 0, -3, -3, -1][g] * d
                        };
                        if op == "pure" {
                            room(&std::array::from_fn::<_, 4, _>(|j| {
                                if j < (ids[0] as usize) {
                                    2
                                } else {
                                    0
                                }
                            }))
                        } else {
                            let (v, w) = ids.split_at(4);
                            assert_eq!(w.len(), 4);
                            assert!(
                                v == w && v[3] != 0
                                    || v.iter().zip(w).filter(|(a, b)| a != b).count() == 1
                                        && v.iter()
                                            .zip(w)
                                            .all(|(&a, &b)| a == b || (a - b).abs() == 2)
                            );
                            let mut total = 0;
                            for &u in a.rows.keys().filter(|u| u[0] == high) {
                                if (0..4).all(|j| {
                                    (u[j + 1] - v[j]).abs() == 1 && (u[j + 1] - w[j]).abs() == 1
                                }) {
                                    total += val(u)
                                }
                            }
                            if high == m - 1 {
                                assert!(a.rows.contains_key(&[high, 1, 1, 1, 1]));
                                total -= 2 * d;
                            }
                            room(v) + room(w) - 2 * total
                        }
                    };
                    cost += scale * line;
                }
                let mut unit = 0;
                for p in strict.chunks(2) {
                    assert!(p[1] > 0);
                    unit += x[p[0] as usize] * i128::from(p[1]);
                }
                assert!(cost + unit <= 0, "{l} {cost} {unit}");
                bad |= unit > 0 && unit - cost > 0;
            }
            assert!(bad);
            *tally
                .entry(used[0].0.split_whitespace().next().unwrap())
                .or_insert(0) += 1;
        }
        assert!(left.is_empty());
        assert_eq!(open, 311);
        println!("411 unique ids, cuts by leading row {tally:?}; all opposite price mutations rejected, {open} pending");
    }
}
fn main() {
    cert::verify()
}
