// Two-layer tests only. No field module or maps are inferred from an allowed count.
fn branches(m: i32, extra: i32) -> Vec<(i32, i32)> {
    let mut ans = vec![];
    // SU(2) fundamental character l. At -I its value is -2.
    for sing in 0..=m {
        for dbl in 0..=1 {
            if sing - 2 * dbl != 0 {
                continue;
            }
            for e in 0..=1 + extra {
                if -m + sing + e == -2 * dbl {
                    ans.push((dbl, e));
                }
            }
        }
    }
    ans
}
fn main() {
    for (title, m, n, want) in [
        ("ordinary plus scalar/vector parameters", 2, 0, vec![]),
        ("one extra two-form parameter", 3, 0, vec![]),
        ("one extra spinor parameter", 2, 1, vec![(0, 2)]),
        ("two extra two-form parameters", 4, 0, vec![(1, 0)]),
        ("one new singlet in next slot", 2, 1, vec![(0, 2)]),
        ("one more two-form and spinor", 3, 1, vec![]),
    ] {
        let v = branches(m, n);
        assert_eq!(v, want);
        println!("{title}: {v:?}");
    }
    let mut pairs = vec![];
    for a in 0..=1 {
        for b in 0..=1 {
            for e in 0..=1 {
                for g in 0..=1 {
                    if -2 * a == -2 + 2 * b + e && -2 * b == -2 + 2 * a + g {
                        pairs.push((a, b, e, g));
                    }
                }
            }
        }
    }
    assert_eq!(pairs, [(0, 1, 0, 0), (1, 0, 0, 0)]);
    println!("opposite b and next invariants {pairs:?}");
}
