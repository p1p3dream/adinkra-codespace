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

        let rank: M<_, _> = include_str!("ten_seven_rank.log")
            .lines()
            .filter(|s| s.starts_with("list "))
            .map(|s| (id(s), s))
            .collect();
        for l in include_str!("ten_marked_form.log")
            .lines()
            .filter(|l| l.starts_with("pending [45, 44,"))
        {
            let k = id(l);
            if !matches!(k[2], 29 | 30) {
                continue;
            }
            let r = rays(rank[&k]);
            let val = |x: P, w: W| {
                a.rows.get(&w).map_or(0, |c| {
                    k.iter()
                        .zip(x)
                        .map(|(&i, y)| y * c[i] as i128)
                        .sum::<i128>()
                })
            };
            let q = |x: P| {
                let t = x[0];
                assert_eq!(x[1], t);
                let p = val(x, [13, 3, 3, 1, 1]) - t;
                let y = val(x, [13, 3, 3, 3, 1]) - t;
                assert_eq!(
                    val(x, [13, 1, 1, 1, 1]) + val(x, [13, 3, 1, 1, 1]),
                    2 * t + if k.contains(&27) { x[5] } else { 0 }
                );
                (t, p, y)
            };
            let rr: Set<_> = r.iter().copied().map(q).collect();
            println!(
                "{k:?} {} max {} free {:?} tiny {:?}",
                r.len(),
                rr.iter().map(|s| s.0).max().unwrap(),
                rr.iter().filter(|s| s.0 == 0).count(),
                rr.iter().take(6).collect::<Vec<_>>()
            );
        }
    }
}
fn main() {
    cert::run()
}
