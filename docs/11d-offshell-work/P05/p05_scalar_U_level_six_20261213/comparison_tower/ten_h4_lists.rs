mod x {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let mut n = 0;
        let mut cut = 0;
        let mut pending = 0;
        for l in include_str!("ten_h1_cap.log")
            .lines()
            .filter(|l| l.starts_with("pending ["))
        {
            let k = nums(l);
            n += 1;
            if k.starts_with(&[45, 44]) && [29, 30].contains(&k[2]) && !k.contains(&27) {
                for &i in &k {
                    let b = |j| i64::from(i == j);
                    let r = |w: W| a.rows[&w][i as usize];
                    assert_eq!(r([12, 4, 2, 2, 2]), b(44) + b(45) + b(28) + b(30) + b(20));
                    assert_eq!(r([12, 2, 2, 2, 2]), b(44) + b(45) + b(29) - b(20));
                    assert_eq!(r([13, 3, 3, 1, 1]), b(44) + b(29) - b(30));
                    assert_eq!(r([13, 3, 3, 3, 1]), b(45) + b(30));
                }
                if !k.contains(&20) {
                    println!("cut {k:?}");
                    cut += 1;
                    continue;
                }
                pending += 1;
            }
            println!("{l}");
        }
        assert_eq!((n, cut, pending), (20, 3, 3));
        println!("pending count 17");
    }
}
fn main() {
    x::run()
}
