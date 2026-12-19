// Generic combinatorial and arithmetic controls; not a physical run.
use std::collections::BTreeSet;
fn main() {
    let n = 8usize;
    let mut a = BTreeSet::new();
    for i in 0..2 * n {
        for j in 0..2 * n {
            if (i < n) != (j < n) {
                a.insert((i, j));
            }
        }
    }
    let odd = a.clone();
    for &(i, j) in &odd {
        for &(k, l) in &odd {
            if j == k {
                a.insert((i, l));
            }
        }
    }
    assert_eq!(a.len(), 4 * n * n);
    // old invertible odd swap Q(x_i)=y_i, Q(y_i)=x_i
    let rank = |j: usize| {
        let proj = |i| i == 0 || i == j;
        (0..2 * n)
            .filter(|&i| proj(i) != proj((i + n) % (2 * n)))
            .count()
    };
    assert_eq!(rank(n + 1), 4);
    assert!(rank(n + 1) < n);
    assert_eq!(rank(n), 0);
    println!(
        "{} odd units; {} total; commutator ranks 4 and 0",
        odd.len(),
        a.len()
    );
    let parent = (5632 - 517 + 32 - 1) * (1_u64 << 32);
    assert_eq!(parent, 22053988007936 + 47913697280);
    println!(
        "parent {parent}; null one set {}, two sets {}",
        1 << 8,
        1 << 16
    );
    // D5 branches for incidence B4 fibre E=F x F x 44 first coord <= 6
    let mut tails = 0;
    let mut neg = 0;
    for b in 0..=12 {
        for c in (0..=b).rev().step_by(2) {
            for d in (0..=c).rev().step_by(2) {
                for e in (0..=d).rev().step_by(2) {
                    let a = [b + 4, b, c, d, e];
                    let branch = |x: [i32; 5]| {
                        (0..5).all(|i| {
                            a[i] >= x[i].abs()
                                && (a[i] - x[i]) % 2 == 0
                                && (i == 4 || x[i] >= a[i + 1])
                        })
                    };
                    assert!(branch([b, c, d, e, e]));
                    assert!(branch(a));
                    tails += 1;
                    if !branch([b, c, d, e, 0]) {
                        assert!(b % 2 != 0);
                        neg += 1;
                    }
                }
            }
        }
    }
    assert_eq!((tails, neg), (336, 126));
    println!("B5 parity-correct common tail {tails}; last-slot zero rejected {neg}");
}
