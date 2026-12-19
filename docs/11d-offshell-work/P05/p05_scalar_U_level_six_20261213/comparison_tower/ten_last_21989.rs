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
        for (w, c) in &a.rows {
            let cost = c[77] + 2 * c[44] + c[45];
            if w[0] >= 12 && cost != 0 {
                println!("layer {w:?} {cost}");
            }
            if cost >= 0
                || a.keys
                    .iter()
                    .enumerate()
                    .any(|(i, k)| dimension(*k) <= 232 && c[i] > 0)
            {
                continue;
            }
            println!("negative {w:?} {cost}");
        }
    }
}
fn main() {
    check::run()
}
