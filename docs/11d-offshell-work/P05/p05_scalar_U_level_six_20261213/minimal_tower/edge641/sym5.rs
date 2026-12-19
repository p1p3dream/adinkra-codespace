#![allow(dead_code)]
include!("algebra.inc");
fn main() {
    let gs = gamma();
    let mut s = 17u64;
    let mut rnd = || {
        s = (s * 16807) % 2147483647;
        (s % 9) as i64 - 4
    };
    let u: [[i64; 16]; 16] = std::array::from_fn(|_| std::array::from_fn(|_| rnd()));
    let p = 32003;
    assert_eq!(
        reduce(&mut u.iter().map(|x| x.to_vec()).collect::<Vec<_>>(), p),
        16
    );
    let generators = |r: u32| {
        (0u32..512)
            .filter(move |m| m.count_ones() == r)
            .map(|m| prod(&gs, m))
    };
    let mut sym = vec![];
    for i in 0..5 {
        for j in 0..=i {
            sym.push(
                generators(0)
                    .chain(generators(1))
                    .map(|g| (0..16).map(|t| u[i][im(g, t)] * sg(g, t) * u[j][t]).sum())
                    .collect::<Vec<_>>(),
            );
        }
    }
    println!("symmetric restriction rank {}/10", reduce(&mut sym, p));
    assert_eq!(reduce(&mut sym, p), 10);
}
