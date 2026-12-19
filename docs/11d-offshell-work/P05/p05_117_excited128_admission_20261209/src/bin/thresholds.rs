use serde_json::json;
fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b > 0 {
        (a, b) = (b, a % b)
    }
    a
}
fn dimension(w: [u128; 5], level: u128) -> u128 {
    let r = [9, 7, 5, 3, 1];
    let mut h = std::array::from_fn::<_, 5, _>(|i| w[i] + r[i]);
    h[0] += 2 * level;
    let (mut n, mut d) = (1u128, 1u128);
    let mut mul = |a, b| {
        n *= a;
        d *= b;
        let g = gcd(n, d);
        n /= g;
        d /= g;
    };
    for i in 0..5 {
        mul(h[i], r[i]);
        for j in i + 1..5 {
            mul(h[i] * h[i] - h[j] * h[j], r[i] * r[i] - r[j] * r[j]);
        }
    }
    assert_eq!(d, 1);
    n
}
fn main() {
    let w = [[4, 4, 0, 0, 0], [3, 3, 1, 1, 1], [2, 2, 2, 2, 0]];
    let cases: Vec<_> = (1..=9u128)
        .flat_map(|b| (0..=1).flat_map(move |i| (0..=1).map(move |j| [b, b + i, b + i + j])))
        .filter(|t| t[1] >= 2 && t[2] <= 9)
        .map(|t| {
            let dim = (0..3)
                .flat_map(|i| (0..t[i]).map(move |k| dimension(w[i], k)))
                .sum::<u128>();
            (t, dim)
        })
        .collect();
    let min = cases.iter().map(|v| v.1).min().unwrap();
    assert_eq!(min, 16125);
    assert_eq!(
        cases
            .iter()
            .filter(|v| v.1 == min)
            .map(|v| v.0)
            .collect::<Vec<_>>(),
        vec![[1, 2, 2]]
    );
    assert!(
        cases
            .iter()
            .all(|(t, d)| (*d == min) == (t[0] <= 1 && t[2] <= 2))
    );
    let next = [dimension(w[0], 1), dimension(w[2], 2)];
    assert_eq!(next, [7150, 15400]);
    println!(
        "{}",
        json!({"conditional_premise":"documented standalone-117 identifications and first excited 128 excluded","sharp_threshold_floor":[1,2,2],"dimension_lower_bound":min as u64,"additional_excluded_dimension":dimension(w[1],1) as u64,"equality_iff_present_both":[next[0] as u64,next[1] as u64],"meaning":"the thresholds are bounded below, not proved equal to the floor"})
    );
}
