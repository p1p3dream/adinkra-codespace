include!("h_sieve.rs");
fn main() {
    let (_, rows) = prices();
    let mut bins = M::new();
    let mut fits = M::new();
    for (mut x, (t, s)) in supports() {
        prune(&mut x, &rows);
        *bins.entry(x.len()).or_insert(0) += 1;
        fits.entry(x).or_insert((t, s));
    }
    println!("sizes {bins:?} count {}", fits.len());
    for (x, (t, s)) in fits.iter().take(4) {
        println!("case {t:?} {s:?} {x:?}");
    }
}
