include!("ten_m5core.rs");
fn main() {
    for (i, b, r) in spaces() {
        let (_, _, _, _, axes) = sym(&r);
        for (h, base) in axes {
            println!("L{i} h={h:?} centre={base:?}")
        }
    }
}
