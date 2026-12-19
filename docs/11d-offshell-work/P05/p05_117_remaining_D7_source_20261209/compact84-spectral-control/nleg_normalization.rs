// Characteristic-zero exterior calculation in the native orthogonal convention.
// Constants in the check are integral. No pole row or cochain is evaluated.
const E: [i32; 10] = [1, 1, -1, 1, -1, 1, -1, 1, -1, 4];
fn left(i: usize, m: usize) -> Option<(usize, i32)> {
    if m & (1 << i) != 0 {
        return None;
    }
    Some((
        m | (1 << i),
        if (m & ((1 << i) - 1)).count_ones() % 2 == 0 {
            1
        } else {
            -1
        },
    ))
}
fn deriv(i: usize, j: usize, m: usize) -> Vec<(usize, i32)> {
    let legs: Vec<usize> = (0..10).filter(|k| m & (1 << k) != 0).collect();
    let mut out = vec![];
    for (p, &a) in legs.iter().enumerate() {
        let (b, k) = if a == i {
            (j, E[i])
        } else if a == j {
            (i, -E[j])
        } else {
            continue;
        };
        let mut l = legs.clone();
        l[p] = b;
        let mut sign = 1;
        let mut mask = 0;
        for (s, &z) in l.iter().enumerate() {
            if l[s + 1..].contains(&z) {
                sign = 0;
                break;
            }
            mask |= 1 << z;
            for &zz in &l[s + 1..] {
                if z > zz {
                    sign = -sign
                }
            }
        }
        if sign != 0 {
            out.push((mask, k * sign))
        }
    }
    out
}
fn main() {
    let (mut n, mut terms) = (0, 0);
    for t in 0..512usize {
        if t.count_ones() != 2 {
            continue;
        }
        let mut actual = [0; 1024];
        let mut wrong = [0; 1024];
        for i in 0..9 {
            if let Some((m, sg)) = left(i, t) {
                for (mask, k) in deriv(i, 9, m) {
                    actual[mask] += sg * k * E[i];
                    wrong[mask] += sg * k;
                    terms += 1
                }
            }
        }
        let (m, s) = left(9, t).unwrap();
        assert_eq!(s, 1);
        assert_eq!(actual[m], 7);
        assert_eq!(actual.iter().filter(|&&k| k != 0).count(), 1);
        assert_ne!(wrong[m], 7);
        n += 1;
    }
    assert_eq!((n, terms), (36, 252));
    println!("{{\"source_pairs\":36,\"nonzero_descendant_terms\":252,\"signed_sum\":7,\"missing_metric_mutation_rejected\":36,\"physical_rows\":0}}");
}
