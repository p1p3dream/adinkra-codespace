#![allow(dead_code)]
include!("algebra.inc");
fn main() {
    // Gram of conjugations on symmetric matrices, augmented by tr(S)I-S.
    for (mask, r) in [
        (14u32, 2u32),
        (21, 0),
        (23, 0),
        (22, 1),
        (15, 1),
        (15, 0),
        (15, 2),
        (22, 2),
    ] {
        let i = (1 << r) - 1;
        let mut terms = Fmap::<_, Vec<u32>>::new();
        for j in 0..512u32 {
            if mask >> j.count_ones() & 1 == 0 || ![2, 3].contains(&((i ^ j).count_ones() % 4)) {
                continue;
            }
            terms
                .entry((j.count_ones(), (i & j).count_ones()))
                .or_default()
                .push(i ^ j);
        }
        let mut mat = vec![];
        for a in (0u32..512).filter(|x| [0, 1, 4].contains(&x.count_ones())) {
            mat.push(
                terms
                    .values()
                    .map(|set| {
                        set.iter()
                            .map(|m| {
                                (-1i64).pow(m.count_ones() * a.count_ones() - (m & a).count_ones())
                            })
                            .sum::<i64>()
                    })
                    .collect::<Vec<_>>(),
            );
        }
        let mut ext = mat.clone();
        for (j, row) in ext.iter_mut().enumerate() {
            row.push(if j == 0 { 15 } else { -1 });
        }
        let gram = |t: &Vec<Vec<i64>>| -> Vec<Vec<i64>> {
            (0..t[0].len())
                .map(|a| {
                    (0..t[0].len())
                        .map(|b| t.iter().map(|v| v[a] * v[b]).sum::<i64>())
                        .collect()
                })
                .collect()
        };
        let d = det(&gram(&mat));
        let aug = det(&gram(&ext));
        if r == 0 && mask != 15 {
            assert!(d > 0 && aug > 0);
        }
        println!(
            "mask {mask} output {r} unknowns {} det {d} augmented {aug}",
            terms.len()
        );
    }
}
fn det(a: &[Vec<i64>]) -> i128 {
    if a.is_empty() {
        return 1;
    }
    a[0].iter()
        .enumerate()
        .map(|(i, &x)| {
            (-1i128).pow(i as u32)
                * x as i128
                * det(&a[1..]
                    .iter()
                    .map(|r| {
                        r.iter()
                            .enumerate()
                            .filter_map(|(j, &t)| (i != j).then_some(t))
                            .collect()
                    })
                    .collect::<Vec<_>>())
        })
        .sum()
}
