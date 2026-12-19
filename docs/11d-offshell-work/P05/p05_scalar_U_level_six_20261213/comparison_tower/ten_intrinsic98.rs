// B5, doubled orthogonal coordinates. Vector tensor via signed Weyl numerators.
use std::collections::BTreeMap;
type W = [i64; 5];
const R: W = [9, 7, 5, 3, 1];
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn dim(w: W) -> i64 {
    let x = add(w, R);
    let d = |a: W| {
        let mut v = 1i128;
        for i in 0..5 {
            v *= a[i] as i128;
            for j in i + 1..5 {
                v *= (a[i] * a[i] - a[j] * a[j]) as i128;
            }
        }
        v
    };
    assert_eq!(d(x) % d(R), 0);
    (d(x) / d(R)) as i64
}
fn vector(w: W) -> Vec<W> {
    let mut m = BTreeMap::new();
    for j in -5i64..=5 {
        let mut x = add(w, R);
        if j != 0 {
            x[j.unsigned_abs() as usize - 1] += 2 * j.signum()
        }
        let mut sign = 1;
        for a in &mut x {
            if *a < 0 {
                sign *= -1;
                *a = -*a
            }
        }
        for i in 0..5 {
            for k in i + 1..5 {
                if x[i] < x[k] {
                    sign *= -1;
                    x.swap(i, k)
                }
            }
        }
        if x[4] == 0 || x.windows(2).any(|z| z[0] == z[1]) {
            continue;
        }
        *m.entry(std::array::from_fn(|i| x[i] - R[i])).or_insert(0) += sign;
    }
    assert!(m.values().all(|s| *s == 1 || *s == 0));
    let v: Vec<W> = m
        .into_iter()
        .filter_map(|(x, s)| (s == 1).then_some(x))
        .collect();
    assert_eq!(v.iter().copied().map(dim).sum::<i64>(), 11 * dim(w));
    v
}
fn cone(w: W) -> bool {
    matches!(w[1..], [4, 0, 0, 0] | [2, 2, 2, 0] | [3, 1, 1, 1])
}
fn main() {
    let ordinary = [
        [0; 5],
        [4, 0, 0, 0, 0],
        [1; 5],
        [2, 2, 2, 0, 0],
        [3, 1, 1, 1, 1],
    ];
    let mut missing = 0;
    let mut cover = BTreeMap::new();
    for (i, w) in ordinary.into_iter().enumerate() {
        let v = vector(w);
        let a: Vec<_> = v.iter().copied().filter(|x| cone(*x)).map(dim).collect();
        println!(
            "{} {:?}: vector product {:?}, wave matches {:?}",
            dim(w),
            w,
            v.iter().copied().map(dim).collect::<Vec<_>>(),
            a
        );
        assert_eq!(a, [vec![], vec![], vec![], vec![330], vec![1408]][i]);
        if a.is_empty() {
            missing += dim(w);
            *cover.entry((0, w)).or_insert(0usize) |= 1 << i;
            for b in v {
                *cover.entry((1, b)).or_insert(0) |= 1 << i;
            }
        }
    }
    let mut cost = [100000; 8];
    cost[0] = 0;
    for ((_, b), bits) in cover {
        for (i, c) in cost.into_iter().enumerate() {
            cost[i | bits] = cost[i | bits].min(c + dim(b))
        }
    }
    assert_eq!(
        (ordinary.map(dim).iter().sum::<i64>(), missing, cost[7]),
        (583, 98, 43)
    );
    println!(
        "unavailable {} of 583; minimum defect cover {}",
        missing, cost[7]
    );
    let c0 = [[10, 4, 0, 0, 0], [11, 3, 1, 1, 1], [10, 2, 2, 2, 0]];
    let c1 = c0.map(|mut x| {
        x[0] += 2;
        x
    });
    let (u, v) = (
        c0.map(dim).iter().sum::<i64>(),
        c1.map(dim).iter().sum::<i64>(),
    );
    assert_eq!((u, 11 * u - v), (731105, 6128529));
    println!(
        "selected layers {} {}, linear relations {}, invisible >= {}",
        u,
        v,
        11 * u - v,
        586663 + v
    );
}
