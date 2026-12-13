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
    let dim = |t: [u128; 3]| -> u128 {
        (0..3)
            .map(|i| (0..t[i]).map(|j| dimension(w[i], j)).sum::<u128>())
            .sum()
    };
    assert_eq!(dim([1, 2, 2]), 16125);
    assert_eq!(dimension(w[0], 1), 7150);
    assert_eq!(dimension(w[2], 2), 15400);
    let mut cases = vec![];
    for absent44 in [false, true] {
        for absent84 in [false, true] {
            let mut possible = vec![];
            for a in 1..=9 {
                for i in 0..2 {
                    for j in 0..2 {
                        let t = [a, a + i, a + i + j];
                        if t[1] < 2 || t[2] < 2 || t[2] > 9 {
                            continue;
                        }
                        if (t[0] > 1) == absent44 && (t[2] > 2) == absent84 {
                            possible.push(t);
                        }
                    }
                }
            }
            let t = *possible.iter().min_by_key(|&&t| dim(t)).unwrap();
            cases.push(json!({"absent_7150":absent44,"absent_15400":absent84,"minimum_allowed_thresholds":t.map(|x|x as u64),"defect_lower_bound":dim(t) as u64}));
            if absent44 && absent84 {
                assert_eq!(t, [2, 2, 3]);
                assert!(possible.iter().all(|&s| (dim(s) == 38675) == (s[1] == 2)));
            }
        }
    }
    println!(
        "{}",
        json!({"cases":cases,"scope":"conditional implications from the characteristic-zero matched tower identifications, not independent occurrence tests","if_both_absent_equality_iff_present_spinor_index":2,"dimension_of_next_spinor":dimension(w[1],2) as u64,"if_all_three_absent_lower_bound":(38675+dimension(w[1],2)) as u64})
    );
}
