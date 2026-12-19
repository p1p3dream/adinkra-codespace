mod x {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        for k in [104, 77, 45, 44, 28, 27, 8, 18] {
            println!("{k} {}", a.rows[&[13, 3, 3, 1, 1]][k]);
        }
    }
}
fn main() {
    x::run()
}
