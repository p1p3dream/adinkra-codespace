mod bank {
    include!("ten_sparse.rs");
    pub fn eval() {
        let a = data();
        for i in [0, 1, 3, 7, 8, 9, 27, 28] {
            let m = NAMES.map(|w| a.rows[&w][i]);
            let mut h = [0; 10];
            for (w, x) in &a.rows {
                if w[1] == 0 {
                    h[(w[0] / 2) as usize] = x[i];
                }
            }
            println!(
                "{i} {:?} cap {} {:?} h {:?} tr {}",
                a.keys[i], a.cap[i], m, h, a.cost[i]
            );
        }
    }
}
fn main() {
    bank::eval();
}
