mod bank {
    include!("ten_sparse.rs");
    pub fn eval() {
        let a = data();
        for (w, v) in &a.rows {
            if w[1] == 0 || NAMES.contains(w) {
                println!("{w:?} x={} c={}", v[7] + v[1], v[1]);
            }
        }
        for i in [0, 1, 3, 7, 8, 9, 27, 28] {
            println!("{i} {:?} cap {}", a.keys[i], a.cap[i]);
        }
    }
}
fn main() {
    bank::eval();
}
