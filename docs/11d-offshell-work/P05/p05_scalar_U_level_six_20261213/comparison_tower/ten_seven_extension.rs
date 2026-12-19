// New pure-S length price, including other spectators. No enumeration of lifts.
mod core {
    include!("ten_sparse.rs");
    type P = [i64; 7];
    fn add(u: P, v: P, k: i64) -> P {
        std::array::from_fn(|i| u[i] + k * v[i])
    }
    fn main0() {
        let a = data();
        let mut status = M::new();
        let pending: Set<Vec<i64>> = include_str!("ten_seven_aperture.log")
            .lines()
            .filter(|s| s.starts_with("pending "))
            .map(nums)
            .collect();
        let mut closed = Set::new();
        let mut first = M::new();
        for s in include_str!("ten_seven_prefix.partial").lines() {
            let v = nums(s);
            let id = v[..7].to_vec();
            assert!(pending.contains(&id));
            if s.starts_with("empty ") {
                assert!(closed.insert(id));
            } else {
                assert!(first.insert(id, v[11..].to_vec()).is_none());
            }
        }
        assert_eq!((pending.len(), closed.len(), first.len()), (9571, 94, 958));
        let mut seen = Set::new();
        let mut resume = false;
        let mut saved = include_str!("ten_seven_long.log").lines();
        assert_eq!(saved.clone().count(), 443);
        for l in include_str!("ten_seven_rank.log")
            .lines()
            .filter(|l| l.starts_with("list "))
        {
            let v = nums(l);
            let ids = v[..7].to_vec();
            if !pending.contains(&ids) || closed.contains(&ids) {
                continue;
            }
            assert!(seen.insert(ids.clone()));
            if let Some(before) = saved.next() {
                assert_eq!(nums(before.split(']').next().unwrap()), ids);
                *status
                    .entry(before.split_whitespace().next().unwrap())
                    .or_insert(0) += 1;
                println!("{before}");
                continue;
            }
            let h = 8 + a.keys[ids[0] as usize][0];
            let val = |m: i64, w: [i64; 4]| {
                a.rows
                    .get(&[m, w[0], w[1], w[2], w[3]])
                    .map_or([0; 7], |r| std::array::from_fn(|i| r[ids[i] as usize]))
            };
            let s = val(h, [1; 4]);
            let z = val(h, [3, 1, 1, 1]);
            let w = val(h, [3, 3, 1, 1]);
            let g1 = val(h - 1, [2, 0, 0, 0]);
            let g2 = val(h - 1, [2, 2, 0, 0]);
            let h1 = val(h - 1, [4, 0, 0, 0]);
            let h2 = val(h - 1, [4, 2, 0, 0]);
            let p = add(s.map(|x| 4 * x), add(g1, g2, 2), -1);
            let e = add(z.map(|x| 2 * x), h1, -1);
            let f = add(add(z, w, 1).map(|x| 2 * x), h2, -1);
            let evaluate = |row: P, r: &[i64]| -> i128 {
                row.iter()
                    .zip(r)
                    .map(|(&x, &y)| x as i128 * y as i128)
                    .sum()
            };
            let mut tag = "pending";
            if h >= 11 {
                for (kind, row) in [
                    ("base", p),
                    ("first", add(p, e, 1)),
                    ("second", add(p, f, 2)),
                    ("both", add(add(p, e, 1), f, 2)),
                ] {
                    let mut strict = [true; 7];
                    let mut valid = true;
                    for r in v[7..].chunks_exact(7) {
                        let cost = evaluate(row, r);
                        if cost < 0 {
                            valid = false;
                            break;
                        }
                        if cost == 0 {
                            for i in 0..7 {
                                strict[i] &= r[i] == 0;
                            }
                        }
                    }
                    if valid && strict.contains(&true) {
                        let j = strict.iter().position(|&v| v).unwrap();
                        tag = kind;
                        if let Some(y) = first.get(&ids) {
                            assert_eq!(y.len(), 7);
                            assert!(evaluate(row, y) > 0);
                            if kind == "base" {
                                assert!(
                                    a.rows.iter().any(|(w, c)| w[0] == h
                                        && w[1..] != [1; 4]
                                        && evaluate(
                                            std::array::from_fn(|i| c[ids[i] as usize]),
                                            y
                                        ) > 0),
                                    "{ids:?} {y:?} h={h}"
                                );
                            }
                        }
                        println!("{kind} {ids:?} row {row:?} witness-index {j}");
                        break;
                    }
                }
            }
            if tag == "pending" {
                println!("pending {ids:?}");
            }
            if ids == [77, 45, 30, 29, 28, 10, 9] {
                eprintln!("unfinished lattice slot {ids:?} h={h} {tag}");
                resume = true;
            }
            *status.entry(tag).or_insert(0) += 1;
        }
        assert!(resume);
        assert_eq!(seen.len() + closed.len(), pending.len());
        println!("94 earlier empty, separate prices {status:?}");
    }
    pub fn go() {
        main0()
    }
}
fn main() {
    core::go()
}
