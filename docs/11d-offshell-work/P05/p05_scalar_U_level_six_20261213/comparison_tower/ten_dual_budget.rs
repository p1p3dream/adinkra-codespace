mod f {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut hits = Set::new();
        let mut todo = Set::new();
        for k in include_str!("ten_z_sets_check.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
            .map(nums)
        {
            assert!(todo.insert(k.clone()));
            assert_eq!(k.len(), 7);
            let m = a.keys[k[0] as usize][0] + 8;
            if ![43, 105].contains(&k[0])
                || !k.iter().any(|&i| a.rows[&[m, 2, 0, 0, 0]][i as usize] > 0)
            {
                continue;
            }
            let mut gd = vec![];
            let mut hd = vec![];
            if a.rows.iter().any(|(&w, r)| {
                w[0] >= m - 1
                    && ![
                        [m, 0, 0, 0, 0],
                        [m, 2, 0, 0, 0],
                        [m - 1, 1, 1, 1, 1],
                        [m - 1, 3, 1, 1, 1],
                    ]
                    .contains(&w)
                    && k.iter().any(|&i| r[i as usize] != 0)
            }) {
                continue;
            }
            for &i in &k {
                let c = |w: W| a.rows[&w][i as usize];
                let (d, t, n, w) = (
                    c([m, 0, 0, 0, 0]),
                    c([m, 2, 0, 0, 0]),
                    c([m - 1, 1, 1, 1, 1]),
                    c([m - 1, 3, 1, 1, 1]),
                );
                gd.push(
                    c([m - 2, 2, 2, 2, 0]) + c([m - 2, 2, 2, 2, 2]) - 2 * n - 2 * w + d + 2 * t,
                );
                hd.push(c([m - 2, 4, 2, 0, 0]) + c([m - 2, 4, 2, 2, 0]) - 2 * w);
                assert!(t >= 0);
            }
            let cost: Vec<_> = k
                .iter()
                .enumerate()
                .map(|(j, &i)| gd[j] + hd[j] - a.rows[&[m, 2, 0, 0, 0]][i as usize])
                .collect();
            let feasible = nums(
                include_str!("ten_seven_rank.log")
                    .lines()
                    .find(|s| s.starts_with(&format!("list {k:?} ")))
                    .unwrap()
                    .split_once(']')
                    .unwrap()
                    .1,
            );
            assert_eq!(feasible.len() % 7, 0);
            assert!(!feasible.is_empty());
            let raw: Vec<i64> = feasible
                .chunks_exact(7)
                .map(|x| x.iter().zip(&cost).map(|(u, v)| u * v).sum())
                .collect();
            let max = raw.iter().max().unwrap();
            println!("delta-max {k:?} {max}");
            if *max <= 0
                && (0..7).any(|j| {
                    feasible
                        .chunks_exact(7)
                        .zip(&raw)
                        .all(|(x, &v)| x[j] == 0 || v < 0)
                })
            {
                hits.insert(k.clone());
            }
            println!("check {k:?} height {m} delta {gd:?} {hd:?}");
        }
        assert_eq!(todo.len(), 109);
        for k in &todo {
            println!(
                "{} {k:?}",
                if hits.contains(k) { "dual" } else { "pending" }
            )
        }
        println!("{} dual; {} pending", hits.len(), todo.len() - hits.len())
    }
}
fn main() {
    f::run()
}
