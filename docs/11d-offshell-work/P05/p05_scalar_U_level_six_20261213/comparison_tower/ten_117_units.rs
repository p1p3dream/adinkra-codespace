// Finite character comparison. No evaluation of any physical map.
use std::collections::BTreeSet;
type W = [i128; 5];
const LAYERS: &str = include_str!("../../p05_117_vertex_exact_thresholds_20261209/layers.json");
const REL: &str = include_str!("../../p05_117_origin_basechange_20261209/receipts/relations.json");
const REL2: &str = include_str!(
    "../../p05_117_origin_basechange_20261209/receipts/relations-independent-audit.json"
);
fn gcd(mut x: i128, mut y: i128) -> i128 {
    while y != 0 {
        (x, y) = (y, x % y);
    }
    x
}
fn dim(w: W) -> i128 {
    let r = [9, 7, 5, 3, 1];
    let mut n = 1;
    let mut d = 1;
    for i in 0..5 {
        let x = w[i] + r[i];
        n *= x;
        d *= r[i];
        for j in 0..i {
            let y = w[j] + r[j];
            n *= y * y - x * x;
            d *= r[j] * r[j] - r[i] * r[i];
        }
        let g = gcd(n, d);
        n /= g;
        d /= g;
    }
    assert_eq!(d, 1);
    n
}
fn main() {
    let mut seen = BTreeSet::new();
    let mut sums = [0; 3];
    let mut generators = vec![];
    let mut min = 99;
    assert!(LAYERS.contains("\"first_present\":[3,4,4]"));
    for (tower, mut w, s) in [
        (44, [4, 4, 0, 0, 0], 3),
        (128, [3, 3, 1, 1, 1], 4),
        (84, [2, 2, 2, 2, 0], 4),
    ] {
        let b = w[0];
        w[0] += 2 * s;
        let mut next = w;
        next[0] += 2;
        let mut n = 0;
        let mut m = 0;
        for i in 0..=10 {
            let mut v = w;
            if i == 10 {
                if w[4] == 0 {
                    continue;
                }
            } else {
                v[i / 2] += if i % 2 == 0 { 2 } else { -2 };
            }
            if v[4] < 0 || v.windows(2).any(|a| a[0] < a[1]) || v == next {
                continue;
            }
            assert!(seen.insert(v));
            min = min.min(v[0]);
            let c: i128 = (0..5)
                .map(|j| v[j] * (v[j] + 2 * (9 - 2 * j as i128)))
                .sum();
            for (a, tag) in [
                (REL, "casimir_times_four"),
                (REL2, "quadratic_weight_casimir_times_four"),
            ] {
                let key = format!("\"mu\":{v:?}").replace(' ', "");
                let rows: Vec<_> = a.split("},{").filter(|r| r.contains(&key)).collect();
                assert_eq!(rows.len(), 1);
                let row = rows[0];
                assert!(row.contains(&format!("\"tower\":{tower}")));
                assert!(row.contains(&format!("\"{tag}\":{c},")));
                if a == REL {
                    assert!(row.contains(&format!("\"lambda\":{w:?}").replace(' ', "")));
                }
            }
            n += dim(v);
            m += 1;
        }
        assert_eq!(n + dim(next), 11 * dim(w));
        sums[0] += dim(w);
        sums[1] += dim(next);
        sums[2] += n;
        generators.push(dim(w));
        println!(
            "tower {tower} doubled {b}+2*{s}={} generator {} next {} relations {m} dim {n}",
            w[0],
            dim(w),
            dim(next)
        );
    }
    assert!(LAYERS.contains(
        &format!("\"matched_minimal_generators_by_tower\":{generators:?}").replace(' ', "")
    ));
    for a in [REL, REL2] {
        assert_eq!(a.matches("\"mu\":").count(), seen.len());
    }
    assert_eq!(
        (min, seen.len(), sums[0], sums[2]),
        (8, 13, 731105, 6128529)
    );
    println!(
        "{} distinct, min first {min} > 4; 11*{} - {} = {}",
        seen.len(),
        sums[0],
        sums[1],
        sums[2]
    );
}
