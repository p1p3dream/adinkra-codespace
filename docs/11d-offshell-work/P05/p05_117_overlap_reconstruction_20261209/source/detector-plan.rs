// Exact Casimir support for the compact Reynolds projector; no cochain reads.
use std::collections::BTreeSet;
fn main() {
    // Ghost four λ factors, at most five radical exterior factors, and
    // the eight-pair right spin lift bounded by 8/2 in doubled weights.
    const LIMIT: i64 = 4 + 5 + 4;
    let rho4 = [14, 10, 6, 2];
    let mut spectrum = BTreeSet::new();
    for a in 0..=LIMIT {
        for b in 0..=a {
            for c in 0..=b {
                for d in 0..=c {
                    let w = [a, b, c, d];
                    if w.iter().any(|x| x % 2 != a % 2) {
                        continue;
                    }
                    let x: i64 = w.into_iter().zip(rho4).map(|(v, r)| v * (v + r)).sum();
                    assert_eq!(x == 0, w == [0; 4]);
                    if x != 0 {
                        spectrum.insert(x);
                    }
                }
            }
        }
    }
    println!(
        "{} exact factors, max eigenvalue {}",
        spectrum.len(),
        spectrum.last().unwrap()
    );
    for x in spectrum {
        println!("{x}\t-1");
    } // (x-C4)/x
}
