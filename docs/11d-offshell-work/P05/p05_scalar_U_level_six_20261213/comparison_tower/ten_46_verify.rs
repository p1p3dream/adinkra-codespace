mod v {
    include!("ten_sparse.rs");
    pub fn run() {
        let mut todo: Set<_> = include_str!("ten_four_check.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
            .map(nums)
            .collect();
        let mut hits = 0;
        let mut keep = 0;
        for l in include_str!("ten_corner_46.log").lines().take(85) {
            let k = nums(l.split_once(']').unwrap().0);
            assert!(todo.remove(&k));
            if l.starts_with("pending ") {
                keep += 1;
                continue;
            }
            assert!(l.starts_with("split "));
            let r = nums(
                include_str!("ten_seven_rank.log")
                    .lines()
                    .find(|s| s.starts_with(&format!("list {k:?} ")))
                    .unwrap()
                    .split_once(']')
                    .unwrap()
                    .1,
            );
            assert!(!r.is_empty() && r.len() % 7 == 0);
            let mut n = 0;
            let mut bmax = 0;
            for x in r.chunks_exact(7) {
                let mut layers = [M::new(), M::new()];
                for (&id, &u) in k.iter().zip(x) {
                    let row = include_str!("ten_faces_left.log")
                        .lines()
                        .find(|s| s.starts_with(&format!("14 {id} ")));
                    if row.is_none() {
                        assert!(id <= 11);
                        continue;
                    }
                    let s = row
                        .unwrap()
                        .split_once(" top ")
                        .unwrap()
                        .1
                        .split_once(" second ")
                        .unwrap()
                        .0;
                    let (y, z) = s.split_once(" lower ").unwrap();
                    for (i, v) in [y, z].into_iter().enumerate() {
                        for e in nums(v).chunks_exact(2) {
                            *layers[i].entry(e[0]).or_insert(0) += e[1] * u;
                        }
                    }
                }
                for t in &mut layers {
                    t.retain(|_, v| *v != 0);
                }
                assert!(layers[0].keys().all(|&a| a == 2220 || a == 2222));
                let a = *layers[0].get(&2220).unwrap_or(&0);
                let b = x[0];
                assert_eq!(layers[0].get(&2222).copied().unwrap_or_default(), b);
                let c = |w| layers[1].get(&w).copied().unwrap_or_default();
                assert_eq!(
                    [c(1111) + c(3111), c(3331), c(3333)],
                    [2 * (a + b), a + b, b]
                );
                n += 1;
                bmax = bmax.max(b);
            }
            assert!(bmax > 0);
            hits += 1;
            println!("{k:?} {n} rays");
        }
        assert_eq!((todo.len(), hits, keep), (0, 14, 71));
        println!("14 ray tables consistent, {keep} pending");
    }
}
fn main() {
    v::run()
}
