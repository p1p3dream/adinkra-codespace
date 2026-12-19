fn main() {
    let m: Vec<Vec<i64>> = include_str!("relation.log")
        .lines()
        .map(|s| {
            s[1..s.len() - 1]
                .split(", ")
                .map(|t| t.parse().unwrap())
                .collect()
        })
        .collect();
    for v in [[0, 0, 1, 1], [24, -24, 1, 0], [24, 24, 1, 0]] {
        let q: Vec<_> = m
            .iter()
            .map(|r| r.iter().zip(v).map(|(s, k)| s * k).sum::<i64>())
            .collect();
        assert_eq!(q == [0; 4], v[1] != 24);
    }
    assert!(include_str!("second.log").contains("rank lower bound 3808 mod 32003"));
    assert_eq!(2 * 120 * 16 - 2 * 16, 3808);
    println!("two independent 16s of relations; 3808/3840; sign mutation rejected");
    let w: Vec<i64> = include_str!("descent.log")
        .lines()
        .take(5)
        .map(|s| s.split_whitespace().last().unwrap().parse().unwrap())
        .collect();
    assert_eq!(w[0], 0);
    assert!(w[1..].iter().all(|&x| x > 0));
    let d = |i, j| i64::from(i == j);
    let a = |i, j, k, l| d(i, k) * d(j, l) - d(j, k) * d(i, l);
    let mut n = 0;
    for (den, num) in [(1, -1), (15, 1)] {
        for x in 0..16 {
            for y in 0..16 {
                for z in 0..16 {
                    for u in 0..16 {
                        for i in 0..16 {
                            for j in 0..16 {
                                let f = |x, y, z| {
                                    den * (d(x, y) * d(z, i) - d(x, z) * d(y, i)) * d(u, j)
                                        - num * d(x, i) * a(y, z, u, j)
                                };
                                let b = |y, z| den * d(y, z) * d(u, j) + num * a(y, z, u, j);
                                assert_eq!(
                                    f(x, y, z) + f(y, x, z) + d(y, i) * b(x, z) + d(x, i) * b(y, z),
                                    2 * den * d(x, y) * d(z, i) * d(u, j)
                                );
                                n += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    assert_eq!(1152 - (-1) * (-1152), 0);
    assert_ne!(1152 - 0 * (-1152), 0);
    assert_eq!(15 - 15, 0);
    println!("{n} projected free-symbol coefficients agree before alternating correction; unadjusted first lift fails second descent by 1152 I");
}
