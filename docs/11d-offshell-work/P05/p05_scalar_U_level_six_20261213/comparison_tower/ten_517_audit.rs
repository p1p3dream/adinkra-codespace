// Independent prices and angular windows for both heads.
include!("c1_layer.rs");
mod direct {
    include!("ten_primitive.rs");
    pub fn verify() {
        let e = powers(
            (0..32)
                .map(|i| std::array::from_fn(|j| 1 - 2 * ((i >> j) & 1) as i128))
                .collect(),
            true,
        );
        for y in [[3, 3, 1, 1, 1], [3; 5]] {
            println!("head {y:?}");
            let mut levels = vec![];
            for i in 1..=16 {
                let mut a = tensor(&chars(&[[0; 5]]), &e[i]);
                if i >= 2 {
                    a = sum(&[(1, &a), (-1, &tensor(&chars(&[[0; 5]]), &e[i - 2]))]);
                }
                let mut v = vec![];
                let mut s = vec![];
                for (&u, _) in &a {
                    let x = weight(u, y.map(|z| -z));
                    if x.iter().map(|k| k * k).sum::<i128>() <= 4 {
                        v.push(cas(u));
                    }
                    if x.iter().all(|k| k * k == 1) {
                        s.push(cas(u));
                    }
                }
                if !v.is_empty() {
                    levels.push(i);
                    assert!(v
                        .iter()
                        .all(|q| 55 * (i as i128) < 95 * i as i128 + cas(y) - 40 - q
                            && 95 * i as i128 + cas(y) - 40 - q < 99 * i as i128));
                }
                if [10, 12, 14].contains(&i) {
                    assert!(
                        !s.is_empty()
                            && s.iter()
                                .all(|q| 96 * (i as i128) < 110 * i as i128 + cas(y) - 55 - q
                                    && 110 * i as i128 + cas(y) - 55 - q < 112 * i as i128)
                    );
                }
                if !v.is_empty() || !s.is_empty() {
                    println!("{i} V {v:?} S {s:?}");
                }
            }
            assert_eq!(
                levels,
                if y[2] == 1 {
                    vec![3, 5, 11, 13, 15]
                } else {
                    vec![5, 11, 13, 15]
                }
            );
        }
    }
}
fn main() {
    let p = prices().1;
    let inv = Cap::from([
        ([0; 5], 1),
        ([2, 0, 0, 0, 0], 1),
        ([2, 2, 0, 0, 0], 2),
        ([2, 2, 2, 0, 0], 1),
        ([3, 1, 1, 1, 1], 1),
    ]);
    let c = p
        .iter()
        .map(|(&u, r)| {
            (
                u,
                inv.iter()
                    .map(|(w, n)| n * r.get(w).copied().unwrap_or(0))
                    .sum::<i64>(),
            )
        })
        .filter(|&(_, n)| n != 0)
        .collect::<Cap>();
    let archived = include_str!("ten_509.log")
        .lines()
        .map(|l| {
            let v = nums(l);
            (w(&v), v[5])
        })
        .collect::<Cap>();
    assert_eq!(c, archived);
    let counts = [
        [0; 5],
        [2, 0, 0, 0, 0],
        [2, 2, 0, 0, 0],
        [2, 2, 2, 0, 0],
        [2, 2, 2, 2, 0],
        [2; 5],
        [1; 5],
        [3, 1, 1, 1, 1],
        [3, 3, 1, 1, 1],
        [3; 5],
    ]
    .map(|w| c.get(&w).copied().unwrap_or(0));
    assert_eq!(counts, [0, 1, 0, 1, 1, 0, 1, 1, 2, 1]);
    println!(
        "509 {} types match, forms 0..5 then S 320 1408 4224: {counts:?}",
        c.len()
    );
    direct::verify();
}
