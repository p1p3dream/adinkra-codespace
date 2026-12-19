mod check {
    include!("ten_sparse.rs");
    fn dimension(w: W) -> i64 {
        let mut n = 1i128;
        let mut d = 1i128;
        for i in 0..5 {
            for j in i + 1..5 {
                for b in [1, -1] {
                    let r = (8 - 2 * i as i64) + b * (8 - 2 * j as i64);
                    n *= (w[i] + b * w[j] + r) as i128;
                    d *= r as i128;
                }
            }
        }
        assert_eq!(n % d, 0);
        (n / d) as i64 * if w[4] > 0 { 2 } else { 1 }
    }

    pub fn run() {
        let a = data();
        for (n, max) in [(7, 77usize), (8, 104), (9, 134), (10, 148)] {
            let m = n + 8;
            let ids: Vec<_> = (0..=max)
                .filter(|&i| a.keys[i][0] >= n - 2 && dimension(a.keys[i]) <= 40000)
                .collect();
            println!(
                "n {n} {:?}",
                ids.iter()
                    .map(|&i| (i, dimension(a.keys[i])))
                    .collect::<Vec<_>>()
            );
            for (w, row) in &a.rows {
                if w[0] < m - 2 || w[1] > 4 {
                    continue;
                }
                let c: Vec<_> = ids
                    .iter()
                    .filter(|&&i| row[i] != 0)
                    .map(|&i| (i, row[i]))
                    .collect();
                if !c.is_empty() {
                    println!("{w:?} {c:?}")
                }
            }
        }
    }
}
fn main() {
    check::run()
}
