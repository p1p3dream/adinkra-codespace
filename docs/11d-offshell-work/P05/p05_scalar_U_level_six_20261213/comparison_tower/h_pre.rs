include!("c1_lib.rs");
fn main() {
    let mut lhs = M::new();
    for s in include_str!("c1_prices.log")
        .lines()
        .filter(|l| l.starts_with("bound "))
    {
        let a = nums(s);
        let u: W = a[..5].try_into().unwrap();
        lhs.insert(u, a[6]);
    }
    each(|w, n, m, r| {
        for j in [8, 9] {
            let mut cost = 0;
            let u = single(&r[j], n, Some(0));
            let v = single(&r[j], n, None);
            let ur = echelon(&u, &mut cost).len();
            let vr = echelon(&v, &mut cost).len();
            let stack = echelon(&[u, v].concat(), &mut cost).len();
            let point = echelon(&single(&r[j], n, Some(1324)), &mut cost).len();
            let pure_a = r[j].len() - vr;
            let pure_b = r[j].len() - ur;
            let cap = lhs[&w] as usize;
            assert!(vr <= cap);
            let trial = echelon(
                &[single(&r[j], n, Some(1324)), single(&r[0], n, Some(814))].concat(),
                &mut cost,
            )
            .len();
            println!("probe {j} {w:?} m {m} stack {stack} first {ur} second {vr} cap {cap} pure {pure_a} {pure_b} generic {point} joint {trial}");
        }
    });
}
