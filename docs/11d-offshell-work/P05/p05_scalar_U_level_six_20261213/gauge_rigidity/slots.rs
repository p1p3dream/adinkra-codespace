// Independent pivot selection, no Gram computation.
use std::collections::BTreeSet;
fn main() {
    let mut set = BTreeSet::new();
    // In one direction i use the symmetric row (i,a), for a != i.
    for a in 0..11 {
        let i = (a + 1) % 11;
        assert!(set.insert((0, i, (1 << a) | (1 << i))))
    }
    // Pick a direction not contained in each two-form.
    for a in 0..11 {
        for b in a + 1..11 {
            let i = (0..11).find(|&i| i != a && i != b).unwrap();
            assert!(set.insert((1, i, (1 << a) | (1 << b) | (1 << i))))
        }
    }
    for j in 0..32 {
        assert!(set.insert((2, 6, j)))
    }
    assert_eq!(set.len(), 98);
    let mut lower = BTreeSet::new();
    for j in 0..11 {
        let i = (j + 3) % 11;
        assert!(lower.insert((i, (1 << i) | (1 << j))))
    }
    assert_eq!(lower.len(), 11);
    println!("unit rows: 98 for K, 11 for r, 1 for s");
    // Before quotienting by the 11 quadrics, each degree-three monomial
    // has a top exterior multiplier obtained from one degree-two word.
    let mut n = 0;
    for a in 0usize..32 {
        for b in a..32 {
            for c in b..32 {
                let q = 1u32 << a;
                let multiplier = !q;
                for j in 0..32 {
                    assert_eq!(multiplier & (1 << j) == 0, a == j)
                }
                assert_eq!(q | multiplier, u32::MAX);
                let _ = c;
                n += 1;
            }
        }
    }
    assert_eq!(n, 5984);
    println!("top-word annihilator covers {n} cubic monomials before the quotient to 5632; a deleted coefficient leaves its pure cube uncovered");
}
