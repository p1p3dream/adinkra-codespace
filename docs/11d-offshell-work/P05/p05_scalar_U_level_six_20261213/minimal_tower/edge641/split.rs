#![allow(dead_code)]
include!("algebra.inc");
include!("split.inc");
fn main() {
    let (gs, om, psi) = seed();
    let a = prod(&gs, 15);
    let l = j2(&gs, a, false, 2);
    let r = restricted(&gs, 15, 2);
    println!(
        "preimages gram {} {} {}",
        inner(&l, &l),
        inner(&l, &r),
        inner(&r, &r)
    );
    let mut cache = Fmap::new();
    let mut outs = vec![];
    for b in 0..2 {
        for v in [&l, &r] {
            outs.push(contract(v, b, &mut cache, &gs, &om, &psi));
        }
    }
    for x in &outs {
        println!("{:?}", outs.iter().map(|t| inner(x, t)).collect::<Vec<_>>());
    }
}
