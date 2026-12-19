mod x {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut n = 0;
        let mut cut = 0;
        for k in include_str!("ten_h4_lists.log")
            .lines()
            .filter(|s| s.starts_with("pending ["))
            .map(nums)
        {
            n += 1;
            if k.starts_with(&[45, 44]) && [29, 30].contains(&k[2]) && !k.contains(&27) {
                assert!(k.contains(&20));
                for &i in &k {
                    let m = |w: W| a.rows[&w][i as usize];
                    let b = |j| i64::from(i == j);
                    let layer = (0..4)
                        .map(|j| {
                            let mut w = [13, 1, 1, 1, 1];
                            w[1..j + 1].fill(3);
                            m(w)
                        })
                        .sum::<i64>();
                    let available = m([12, 2, 2, 2, 2]) + b(45);
                    let required = layer - 4 * b(45) + 3 * b(45);
                    assert_eq!(available - required, -b(20) + b(45) - b(44));
                }
                println!("cut {k:?}");
                cut += 1;
            } else {
                println!("pending {k:?}");
            }
        }
        assert_eq!((n, cut), (17, 3));
        println!("pending count 14");
    }
}
fn main() {
    x::run()
}
