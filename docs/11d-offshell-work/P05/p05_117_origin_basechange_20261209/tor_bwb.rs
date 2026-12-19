// Doubled B5 weights. Positive roots are e_i and e_i±e_j for i<j.
fn cohomology(mu: [i32; 4], t: i32) -> (Option<usize>, [i32; 5]) {
    let rho = [9, 7, 5, 3, 1];
    let wt = [mu[0] + 2 * t, mu[0], mu[1], mu[2], mu[3]];
    let x: [i32; 5] = std::array::from_fn(|i| wt[i] + rho[i]);
    let y = (0..5)
        .flat_map(|i| {
            std::iter::once(x[i]).chain((i + 1..5).flat_map(move |j| [x[i] - x[j], x[i] + x[j]]))
        })
        .collect::<Vec<_>>();
    assert_eq!(y.len(), 25);
    if y.contains(&0) {
        (None, x)
    } else {
        (Some(y.iter().filter(|&&p| p < 0).count()), x)
    }
}
fn main() {
    println!("tower\tdouble_mu\ttwist\tdouble_lambda_plus_rho\tsole_cohomological_degree");
    for (ty, mu) in [(44, [4, 0, 0, 0]), (128, [3, 1, 1, 1]), (84, [2, 2, 2, 0])] {
        for t in -9..=0 {
            let (q, x) = cohomology(mu, t);
            println!(
                "{ty}\t{mu:?}\t{t}\t{x:?}\t{}",
                q.map(|j| j.to_string())
                    .unwrap_or_else(|| "singular".into())
            );
        }
        for q in 1..=9 {
            for t in -(q as i32)..=0 {
                assert_ne!(cohomology(mu, t).0, Some(q));
            }
        }
        let q = if ty == 84 { 3 } else { 1 };
        assert_eq!(cohomology(mu, -1 - (q as i32)).0, Some(q));
        assert_eq!(cohomology(mu, 0).0, Some(0));
    }
}
