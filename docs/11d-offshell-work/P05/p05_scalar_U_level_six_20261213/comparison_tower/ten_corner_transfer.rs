mod f {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let ids: Vec<_> = include_str!("ten_seven_peak.log")
            .lines()
            .filter(|l| l.starts_with("pending "))
            .map(|s| nums(s))
            .collect();
        let k = [45usize, 44, 28, 27, 19, 18];
        let layer = |w: W| {
            [3usize, 4, 5]
                .into_iter()
                .enumerate()
                .any(|(i, n)| w[..n].iter().sum::<i64>() >= [21, 24, 26][i])
        };
        for (&w, c) in &a.rows {
            if layer(w) && k.iter().any(|&j| c[j] != 0) {
                println!(
                    "local {w:?} {:?}",
                    [c[45] + c[44], c[28], c[27], c[19] + c[18], c[18]]
                );
            }
        }
        let mut n = 0;
        for v in &ids {
            let j = v[6] as usize;
            let vanish = a.rows.iter().all(|(&w, c)| !layer(w) || c[j] == 0);
            if v[..6] != k.map(|i| i as i64) {
                continue;
            }
            let extra: Vec<_> = a
                .rows
                .iter()
                .filter(|(&w, c)| layer(w) && c[j] != 0)
                .map(|(w, c)| (w, c[j]))
                .collect();
            let line = include_str!("ten_seven_rank.log")
                .lines()
                .find(|l| l.starts_with(&format!("list {v:?} ")))
                .unwrap();
            let q = nums(line);
            assert_eq!(q.len() % 7, 0);
            let mut sell = 0;
            let mut gap = 0;
            let mut nev = 0;
            for z in q[7..].chunks(7) {
                assert_eq!(z[0], z[1]);
                assert!(z[0] >= z[4]);
                assert!(z[5] >= z[4]);
                assert!(z.iter().all(|&q| q >= 0));
                if z[0] == z[4] {
                    sell += 1;
                    gap += z[5] - z[4];
                    nev += z[6];
                }
            }
            let tag = if vanish && gap == 0 {
                "transfer"
            } else if j == 9 && nev == 0 && extra == vec![(&[7, 7, 7, 1, 1], 1)] {
                "proper"
            } else {
                "open"
            };
            println!("{tag} {v:?} face {sell} gap {gap} extra {nev} changes {extra:?}");
            if tag != "open" {
                n += 1
            }
        }
        assert_eq!(ids.len(), 157);
        println!("transferred {n} left {}", ids.len() - n);
    }
}
fn main() {
    f::run()
}
