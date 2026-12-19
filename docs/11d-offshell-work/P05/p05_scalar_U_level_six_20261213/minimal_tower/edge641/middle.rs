#![allow(dead_code)]
include!("four.inc");
fn main() {
    let (gs, om, psi) = seed();
    let stab: Vec<_> = group(&gs).into_iter().filter(|&u| im(u, 0) == 0).collect();
    let mut blocks = Fmap::<u32, Vec<u32>>::new();
    for m in (0u32..65536).filter(|m| m.count_ones() == 4) {
        blocks.entry(weight(&stab, m, 0)).or_default().push(m);
    }
    let mut total = 0;
    let mut hist = Fmap::new();
    for (&k, words) in &blocks {
        let mut rows = vec![];
        for &m in words {
            let mut z = vec![0; words.len()];
            for (a, x) in col(&om, &psi, &gs, 0, m, 0) {
                assert_eq!(weight(&stab, a / 16, 0), k);
                z[words.binary_search(&(a / 16)).unwrap()] = x;
            }
            rows.push(z);
        }
        let r = reduce(&mut rows, 65521);
        *hist.entry((words.len(), r)).or_insert(0) += 1;
        total += r;
    }
    println!(
        "Omega degree four: (width, rank) counts {hist:?} total {total} of 1820; copies x16 = {}",
        total * 16
    );
}
