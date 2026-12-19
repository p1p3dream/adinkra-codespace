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
        for n in 5..=10 {
            println!(
                "n{n} {:?}",
                a.keys
                    .iter()
                    .enumerate()
                    .filter(|(_, w)| w[0] == n && dimension(**w) < 24000)
                    .map(|(i, w)| (i, dimension(*w)))
                    .collect::<Vec<_>>()
            );
        }
    }
}
fn main() {
    check::run()
}
