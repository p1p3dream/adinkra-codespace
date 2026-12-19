// Verify all valuation bounds for principal-submatrix determinants on singlets.
fn visit(d: &[u32], used: u32, remaining: u32, cost: u32, cb: &mut impl FnMut(u32)) {
    if remaining == 0 {
        cb(cost);
        return;
    }
    let i = remaining.trailing_zeros() as usize;
    for j in 0..d.len() {
        if used >> j & 1 == 0 {
            let lo = if d[i] == d[j] {
                if j > i {
                    0
                } else {
                    2
                }
            } else {
                d[i].abs_diff(d[j])
            };
            visit(d, used | (1 << j), remaining ^ (1 << i), cost + lo, cb);
        }
    }
}
fn check(d: &[u32], groups: &[u32]) {
    let full = (1 << d.len()) - 1;
    let mut cheap = vec![];
    let mut pairs = vec![];
    for mask in 1u32..full {
        let n = mask.count_ones();
        if ![3, 6].contains(&n) {
            continue;
        }
        let mut lo = 100;
        visit(d, full ^ mask, mask, 0, &mut |v| lo = lo.min(v));
        if n == 3 && lo <= 2 {
            cheap.push(mask);
        }
        if n == 6 && lo <= 4 {
            pairs.push(mask);
        }
    }
    let mut cross = 100;
    let mut all = 100;
    fn perm(
        d: &[u32],
        groups: &[u32],
        i: usize,
        used: u32,
        mixed: bool,
        cost: u32,
        lo: &mut u32,
        a: &mut u32,
    ) {
        if i == d.len() {
            *a = (*a).min(cost);
            if mixed {
                *lo = (*lo).min(cost);
            }
            return;
        }
        for j in 0..d.len() {
            if used >> j & 1 != 0 {
                continue;
            }
            let w = if d[i] == d[j] {
                if j > i {
                    0
                } else {
                    2
                }
            } else {
                d[i].abs_diff(d[j])
            };
            let mix = groups.iter().any(|&m| (m >> i ^ m >> j) & 1 != 0);
            perm(
                d,
                groups,
                i + 1,
                used | 1 << j,
                mixed || mix,
                cost + w,
                lo,
                a,
            );
        }
    }
    perm(d, groups, 0, 0, false, 0, &mut cross, &mut all);
    println!(
        "{d:?} cheap triples {cheap:?} cheap sixes {pairs:?} det min {all} crossing min {cross}"
    );
    assert!(cross > d.len() as u32);
    if d.len() == 8 {
        assert_eq!(cheap, [7, 224]);
        assert_eq!(pairs, [231]);
    } else {
        assert_eq!(cheap.len(), 1);
        assert!(groups.contains(&cheap[0]));
    }
}
fn main() {
    check(&[0, 0, 1, 4, 4, 6], &[7, 56]);
    check(&[0, 1, 2, 4, 4, 5], &[7, 56]);
    check(&[0, 1, 1, 3, 4, 6, 6, 7], &[7, 24, 224]);
}
