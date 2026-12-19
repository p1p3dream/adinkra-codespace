include!("h_sieve.rs");
include!("h_price.rs");
fn main() {
    let (_, rows) = prices();
    let a = data();
    for k in [0, 1, 2, 3, 5, 9, 12, 17, 24] {
        let x = a
            .iter()
            .filter(|(_, (_, _, g, _, _))| g.len().min(tr(g).len()) > k + 1)
            .map(|(&w, _)| w)
            .collect::<S<_>>();
        if !x.is_empty() {
            println!("start {k} size {}", x.len());
            let p = price(&x, &rows);
            println!("pass {} len {}", !p.is_empty(), p.len());
        }
    }
}
