// Literal skew tests for the direct-sum obstruction. No mask sign formula.
#![allow(dead_code)]
include!("../minimal_tower/edge641/algebra.inc");
fn tr(a: G) -> i64 {
    (0..16).filter(|&j| im(a, j) == j).map(|j| sg(a, j)).sum()
}
fn trans(a: G) -> G {
    let mut u = [0; 16];
    for j in 0..16 {
        u[im(a, j)] = (j as i32 + 1) * a[j].signum()
    }
    u
}
fn main() {
    let gs = gamma();
    let p = |x| prod(&gs, x);
    let test = |i: u32, input: &[u32], a: u32| {
        let mut out = Fmap::new();
        for j in 0..512u32 {
            if !input.contains(&j.count_ones()) {
                continue;
            }
            let m = mul(trans(p(j)), p(i));
            let mt = trans(m);
            if m == mt {
                continue;
            }
            assert_eq!(mt, m.map(|a| -a));
            let z = mul(m, mul(p(a), mt));
            assert!(z == p(a) || z == p(a).map(|x| -x));
            *out.entry((j.count_ones(), (i & j).count_ones()))
                .or_insert(0) += tr(mul(z, p(a))) / 16;
        }
        out.into_values().collect::<Vec<_>>()
    };
    for (i, j, a, c) in [(0, 2, 1, -5i64), (0, 3, 1, 3), (3, 2, 60, 7)] {
        let input: &[_] = if i == 3 { &[1, 2, 3] } else { &[j] };
        let first = test(i, input, 0);
        let next = test(i, input, a);
        let (l, r) = if i == 0 && j == 2 { (5, -9) } else { (1, c) };
        assert_eq!(first.len(), if i == 3 { 3 } else { 1 });
        assert!(first.iter().zip(&next).all(|(&x, &y)| l * x + r * y == 0));
        assert_ne!(l * 15 - r, 0);
        println!(
            "I={i} input {input:?} rows {first:?} {next:?} combination ({l},{r}) residual {}",
            l * 15 - r
        );
    }
    // Positive identity: if all five grades are present, all skew monomials
    // give the completeness identity for every symmetric test matrix.
    for i in [0, 1, 3, 7, 15] {
        for a in (0u32..512).filter(|m| [0, 1, 4].contains(&m.count_ones())) {
            let t = test(i, &[0, 1, 2, 3, 4], a);
            assert_eq!(t.iter().sum::<i64>(), if a == 0 { 120 } else { -8 });
        }
    }
    println!("all-grade positive controls 680/680");
    let archived = include_str!("../minimal_tower/edge641/blocks.log");
    let trip = archived
        .lines()
        .nth(1)
        .unwrap()
        .split('[')
        .nth(1)
        .unwrap()
        .split(']')
        .next()
        .unwrap()
        .split(", ")
        .map(|i| i.parse::<i64>().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(trip.len(), 16);
    let q = trip.iter().sum::<i64>();
    let g = 36 + 84 + 126;
    assert!(g - 3 * 16 > 16 + 128 && 432 > g);
    assert_eq!(q, 231);
    assert!(128 + 432 - q > g + 1 + 2 * 9);
    println!(
        "independent word capacity: pair lower {} > {}, cycle lower {} > {} (unbounded low grades)",
        g - 48,
        16 + 128,
        128 + 432 - q,
        g + 19
    );
}
