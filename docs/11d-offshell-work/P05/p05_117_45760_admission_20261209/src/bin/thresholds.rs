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
    let defect = |t: [usize; 3]| {
        (0..3)
            .map(|i| (0..t[i]).map(|n| dimension(w[i], n as u128)).sum::<u128>())
            .sum::<u128>()
    };
    assert_eq!(defect([2, 2, 3]), 38675);
    assert_eq!(dimension(w[1], 2), 45760);
    assert_eq!(defect([2, 3, 3]), 84435);
    let mut all = vec![];
    for b in 2..=9 {
        for i in 0..=1 {
            for j in 0..=1 {
                let t = [b, b + i, b + i + j];
                if t[2] < 3 || t[2] > 9 {
                    continue;
                }
                let d = defect(t);
                if t[1] == 2 {
                    assert_eq!(t, [2, 2, 3]);
                } else {
                    assert!(d >= 84435);
                    assert_eq!(d == 84435, t[0] == 2 && t[2] == 3);
                }
                all.push((t, d as u64));
            }
        }
    }
    assert!(all.contains(&([2, 3, 3], 84435)));
    let n = [dimension(w[0], 2) as u64, dimension(w[2], 3) as u64];
    println!(
        "{}",
        json!({"under_prior_exclusions_and_documented_tower_premises":{"if_45760_present":38675,"if_45760_absent_lower_bound":84435,"if_absent_threshold_floor":[2,3,3],"if_absent_equality_iff_both_present":[{"tower":44,"index":2,"dimension":n[0]},{"tower":84,"index":3,"dimension":n[1]}]},"scope":"conditional classification; not an occurrence test"})
    );
}
