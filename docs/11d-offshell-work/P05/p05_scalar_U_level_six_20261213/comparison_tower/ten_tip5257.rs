mod a {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let x = [2, 1, 1, 2, 2, 0, 0, 1, 2, 1];
        for (w, r) in &a.rows {
            if w[0] < 10 {
                continue;
            }
            let m = x.iter().zip(r).map(|(a, b)| a * b).sum::<i64>();
            if m > 0 {
                println!("{w:?} {m}")
            }
        }
    }
}
fn main() {
    a::run()
}
