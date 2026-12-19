include!("h_screenlib.rs");
fn main() {
    let (_, r) = prices();
    let t = data().keys().copied().collect::<Vec<_>>();
    let mut bins = M::new();
    let mut pass = M::new();
    for (i, u, p) in pieces() {
        let s = support(&u, &t, &r, i, 81);
        let k = if i >= 0 { 0 } else { i };
        *bins.entry((k, s.is_some())).or_insert(0) += 1;
        if let Some(v) = s {
            let small = support(&u, &t, &r, i, 1).is_some();
            *pass.entry((k, v.clone(), small)).or_insert(0) += 1;
            println!("open {i} {small} {v:?} via {u:?} poly {p:?}");
        }
    }
    println!("summary {bins:?} {}", pass.len());
    for ((k, v, b), n) in pass {
        println!("group {k} {b} {n} {v:?}");
    }
}
