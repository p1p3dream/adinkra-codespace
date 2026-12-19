// Two outer-degree witnesses plus extension of the comparison on both sides.
// No Bott file, root calculation, or charge tables are read.
fn main() {
    let mut possible = vec![];
    let mut cases = [0; 4];
    for len in 0..=7 {
        for l in -len..=0 {
            let r = l + len;
            // Forward H^1 and dual H^2 survive on the puncture.
            if r == 0 {
                assert!(l + 10 > 1);
                cases[0] += 1;
                continue;
            }
            if l >= -1 {
                assert!(10 - r > 2);
                cases[1] += 1;
                continue;
            }
            // From B=[-4,3] to F, and F to B; endomorphisms of B.
            assert!([l - 3, -4 - r, -7].iter().all(|&n| n + 11 >= 2));
            if l > -4 || r < 3 {
                cases[2] += 1;
                continue;
            }
            cases[3] += 1;
            possible.push((l, r));
        }
    }
    assert_eq!(possible, [(-4, 3)]);
    println!("36 intervals through width 7: forward, dual, retract exclusions and survivor {cases:?}; {possible:?}");
    // Component count reconstructed from the Lorentz tensors of Table 1.
    let v = 11;
    let s = 1 << 5;
    let half = [
        1,
        v,
        v + v * (v - 1) / 2 + s,
        1 + (v * (v + 1) / 2 - 1) + v * (v - 1) * (v - 2) / 6 + s + (v - 1) * s,
    ];
    let slots: Vec<_> = half.iter().chain(half.iter().rev()).copied().collect();
    assert_eq!(slots.iter().sum::<i32>(), 1386);
    assert_eq!(slots, [1, 11, 98, 583, 583, 98, 11, 1]);
    println!("zero-mode component dimensions {slots:?}; sum 1386");
    // Weyl dimension over B5, doubled orthogonal coordinates.
    let rho = [9i128, 7, 5, 3, 1];
    let product = |w: [i128; 5]| {
        let mut res = w.iter().product::<i128>();
        for j in 1..5 {
            for i in 0..j {
                res *= w[i] * w[i] - w[j] * w[j];
            }
        }
        res
    };
    let gens = [[4, 4, 0, 0, 0], [3, 3, 1, 1, 1], [2, 2, 2, 2, 0]].map(|a| {
        let num = product(std::array::from_fn(|i| a[i] + rho[i]));
        let den = product(rho);
        assert_eq!(num % den, 0);
        num / den
    });
    assert_eq!(gens, [1144, 1408, 330]);
    let mu = gens.iter().sum::<i128>();
    let order = 2 * (44 + 128 + 84);
    assert!(mu > order);
    println!("two-term check: {gens:?} require {mu} generators, determinant order {order}");
}
