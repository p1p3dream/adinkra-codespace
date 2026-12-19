mod app {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        for ids in [vec![45, 44], vec![28], vec![27], vec![18], vec![8]] {
            for (&w, r) in &a.rows {
                let n = ids.iter().map(|i| r[*i]).sum::<i64>();
                if n == 0 {
                    continue;
                }
                if w[..4].iter().sum::<i64>() >= 24 {
                    let mut d = 1;
                    for i in 0..4 {
                        for j in 0..i {
                            d *= (w[j] - w[i]) / 2 + (i - j) as i64;
                        }
                    }
                    println!(
                        "{ids:?} {w:?} n={n} dim {}*{} h3 {} h5 {}",
                        d / 12,
                        w[4] + 1,
                        24 - w[3],
                        24 + w[4]
                    );
                }
            }
        }
    }
}
fn main() {
    app::run()
}
