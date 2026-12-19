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

    pub fn run() {
        let a = data();
        let mut prev: Set<_> = include_str!("ten_seven_apply.log")
            .lines()
            .filter(|s| s.starts_with("pending "))
            .map(id)
            .collect();
        let rank: M<_, _> = include_str!("ten_seven_rank.log")
            .lines()
            .filter(|l| l.starts_with("list "))
            .map(|l| (id(l), l))
            .collect();
        let ref4: Set<W> = include_str!("ten_four_face.log")
            .lines()
            .map(|l| label(&nums(l)[2..]))
            .collect();
        assert_eq!(ref4.len(), 10);
        let mut total = 0;
        let mut shapes = M::new();
        for l in include_str!("ten_seven_crowns.log").lines().take(1261) {
            let key = id(l);
            assert!(prev.remove(&key));
            if !l.starts_with("corner ") {
                continue;
            }
            let weights = nums(l.split_once(']').unwrap().1);
            let n = weights.len();
            assert_eq!(n % 2, 0);
            let mut strict = [0i128; 7];
            for v in weights[..n - 2].chunks(2) {
                assert!(v[0] < 7 && v[1] > 0);
                strict[v[0] as usize] += i128::from(v[1])
            }
            assert!(strict.iter().any(|&x| x > 0));
            assert_eq!(weights[n - 2], 401);
            assert!(weights[n - 1] > 0);
            let mut alt = false;
            for x in rays(rank[&key]) {
                let val = |w: W| {
                    a.rows.get(&w).map_or(0, |row| {
                        (0..7).map(|j| x[j] * i128::from(row[key[j]])).sum::<i128>()
                    })
                };
                let t = val([10, 6, 6, 2, 0]);
                let d = val([8, 8, 4, 4, 0]);
                assert_eq!(d, t);
                assert!(dot(strict, x) <= d * i128::from(weights[n - 1]));
                assert_eq!(val([11, 5, 5, 1, 1]), t);
                for &w in a.rows.keys() {
                    if w[..4].iter().sum::<i64>() >= 24 {
                        assert_eq!(val(w), if ref4.contains(&w) { t } else { 0 })
                    }
                    if w[..3].iter().sum::<i64>() >= 22 && w != [10, 6, 6, 2, 0] && val(w) != 0 {
                        assert_eq!(w, [8, 8, 6, 0, 0]);
                        alt = true
                    }
                }
            }
            *shapes.entry(alt).or_insert(0) += 1;
            total += 1;
        }
        assert!(prev.is_empty());
        assert_eq!(total, 252);
        println!("{total} literal FOUR-BRIDGE matches; optional Alt2 spectator {shapes:?}");
    }
}
fn main() {
    cert::run()
}
