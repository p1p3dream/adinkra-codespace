mod m {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut seen = Set::new();
        let mut score = [0, 0];
        for k in include_str!("ten_four_check.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
            .map(nums)
        {
            assert!(seen.insert(k.clone()));
            if !(k[..4] == [46, 45, 29, 28] || k[..5] == [46, 45, 44, 29, 28]) {
                println!("pending {k:?}");
                continue;
            }
            for &idx in &k {
                let mut g = [0; 5];
                let mut v = [0; 5];
                for (&u, c) in &a.rows {
                    if u[0] < 13 || c[idx as usize] == 0 {
                        continue;
                    }
                    assert!(u[0] <= 14);
                    let base = if u[0] == 14 { 0 } else { 1 };
                    let h = u[1..].iter().filter(|&&x| x == base + 2).count();
                    for j in 0..4 {
                        assert_eq!(u[1 + j], base + 2 * i64::from(j < h));
                    }
                    (if base == 0 { &mut g } else { &mut v })[h] += c[idx as usize];
                }
                let d = g[0];
                assert_eq!(
                    g,
                    [
                        d,
                        -d,
                        d,
                        i64::from(idx == 45) - i64::from(idx == 46),
                        i64::from(idx == 46)
                    ]
                );
                assert_eq!(v[0] + v[1], 2 * (g[3] + g[4]) + d);
                assert_eq!(v[3], g[3] + g[4]);
                assert_eq!(v[4], g[4]);
            }
            let h = usize::from(k[2] == 44);
            score[h] += 1;
            println!("split {k:?} mixed {h}");
        }
        assert_eq!(seen.len(), 85);
        assert_eq!(score, [11, 3]);
        println!("11 pure + 3 mixed eliminated; 71 pending");
    }
}
fn main() {
    m::run()
}
