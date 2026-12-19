include!("ten_m5core.rs");
fn main() {
    for (i, b, r) in spaces() {
        let (_, _, _, roots, _) = sym(&r);
        println!(
            "L{i} {}",
            roots
                .iter()
                .map(|(_, a)| {
                    let mut v = *a;
                    v.sort();
                    v.iter().map(|u| u.to_string()).collect::<String>()
                })
                .collect::<Vec<_>>()
                .join(" ")
        );
    }
}
