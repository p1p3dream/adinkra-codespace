mod x {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut n = 0;
        let mut c = 0;
        for l in include_str!("ten_d1_cert.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
        {
            let k = nums(l);
            n += 1;
            if k.starts_with(&[45, 44]) && [29, 30].contains(&k[2]) && !k.contains(&27) {
                c += 1;
                for &i in &k {
                    let b = |j| i64::from(i == j);
                    let m = |w: W| a.rows[&w][i as usize];
                    assert_eq!(
                        m([12, 4, 0, 0, 0]),
                        b(44) + b(30) - b(29) + b(28) - b(20) + b(19) - b(18)
                    );
                    assert_eq!(m([13, 1, 1, 1, 1]), b(44) - b(30) + b(29) - b(28));
                    assert_eq!(m([13, 3, 1, 1, 1]), b(45) + b(30) - b(29) + b(28));
                }
                if k == [45, 44, 30, 29, 28, 20, 9] {
                    println!("cut {k:?}");
                    continue;
                }
            }
            println!("{l}");
        }
        assert_eq!((n, c), (21, 7));
        println!("pending count 20");
    }
}
fn main() {
    x::run()
}
