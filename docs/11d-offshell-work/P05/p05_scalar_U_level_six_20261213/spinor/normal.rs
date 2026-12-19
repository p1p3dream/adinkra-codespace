// Exact delta-valuation models after removing the active matrix factor.
// S = Lambda(8). Charge pairs are exterior multiplication and delta times contraction.
// The active factor contributes 256 states; signs from it agree at both ends.
const D: usize = 256;
type L = [i32; D];
fn in_lattice(l: &L) -> bool {
    (0..D).all(|i| {
        (0..8).all(|j| {
            let b = 1 << j;
            i & b != 0 || (0..=1).contains(&(l[i] - l[i | b]))
        })
    })
}
// Module maps identity on generic frames, source l and target t. Test
// normalized radical r_j, including its square, on every oriented edge.
fn edges(l: &L, t: &L, d: &L) -> bool {
    for i in 0..D {
        for j in 0..8 {
            let b = 1 << j;
            let k = i ^ b;
            let val = |a: &L, i: usize| i32::from(i & b != 0) + a[i] - a[i ^ b];
            if val(l, i) + val(l, k) != 1
                || val(t, i) + val(t, k) != 1
                || val(l, i) + d[k] != d[i] + val(t, i)
            {
                return false;
            }
        }
    }
    true
}
fn test(l: &L, t: &L, expected: [i32; 3]) {
    assert!(in_lattice(l) && in_lattice(t));
    let d: L = std::array::from_fn(|i| l[i] - t[i]);
    assert!(d.iter().all(|&v| v >= 0) && edges(l, t, &d));
    let out = [
        d.iter().filter(|&&v| v > 0).count() as i32,
        d.iter().filter(|&&v| v == 1).count() as i32,
        d.iter().sum(),
    ];
    assert_eq!(out, expected);
    for i in 0..D {
        // Any higher zero must have a radical arrow INTO it from another zero.
        if d[i] > 1 {
            for j in 0..8 {
                let k = i ^ (1 << j);
                let incoming = i32::from((k >> j) & 1 != 0) + l[k] - l[i];
                let outgoing = 1 - incoming;
                if outgoing > 0 {
                    assert_eq!(incoming, 0);
                    assert!(d[k] > 0)
                } else {
                    assert!(d[k] > 0)
                }
            }
        }
    }
    let mut wrong = d;
    wrong[0] += 1;
    assert!(!edges(l, t, &wrong));
    println!(
        "kernel={}, first={}, length={} states, one-cell order mutation rejected",
        256 * out[0],
        256 * out[1],
        256 * out[2]
    );
}
fn main() {
    let std = [0; D];
    let mut plus = std;
    plus[0] = 1;
    // unit complement pairing on full Fock space induces this dual valuation
    let opp = |l: &L| -> L { std::array::from_fn(|i| -l[(D - 1) ^ i]) };
    print!("independent target: ");
    test(&plus, &std, [1, 1, 1]);
    print!("matched dual: ");
    test(&plus, &opp(&plus), [2, 2, 2]);
    let mut wrong = plus;
    wrong[0] = 2;
    assert!(!in_lattice(&wrong));
    print!("higher zeros with extra modes: ");
    test(&plus, &[-1; D], [256, 255, 257]);
    // Restricted family, not a search over all lattices.
    let mut nr = 0;
    for mask in 0usize..256 {
        for r in 0..=8 {
            let l: L = std::array::from_fn(|i| (r - (i & mask).count_ones() as i32).max(0));
            let t = opp(&l);
            let d: L = std::array::from_fn(|i| l[i] - t[i]);
            assert!(in_lattice(&l) && in_lattice(&t) && edges(&l, &t, &d));
            assert_eq!(d.iter().sum::<i32>(), 2 * l.iter().sum::<i32>());
            nr += 1
        }
    }
    println!("{nr} labelled dual cases; single doubled zero fails integrality");
}
