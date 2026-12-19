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
            if m < 14 || !k.iter().any(|&i| a.rows[&[m, 2, 0, 0, 0]][i as usize] > 0) {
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
            if gd.iter().chain(&hd).all(|&x| x <= 0) {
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
