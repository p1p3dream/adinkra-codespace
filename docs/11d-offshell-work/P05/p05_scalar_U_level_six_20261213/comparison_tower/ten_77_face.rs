mod x {
    include!("ten_sparse.rs");
    pub fn run() {
        let a = data();
        let k = [77, 45, 44, 30, 29, 28, 20];
        for i in k {
            println!("{i} {:?}", a.keys[i])
        }
        for (w, r) in a.rows.iter().rev() {
            let v = k.map(|i| r[i]);
            if w[0] >= 11 && v != [0; 7] {
                println!("{w:?} {v:?}");
            }
        }
    }
}
fn main() {
    x::run()
}
