// Constant-rank diagnostics of actual filters with the minimal number of factors.
fn bin(n: usize, k: usize) -> i64 {
    (0..k).fold(1, |x, i| x * (n - i) as i64 / (i + 1) as i64)
}
fn rank(n: usize, d: usize, step: usize) -> i64 {
    let direct: i64 = (0..=n - step * d)
        .map(|k| bin(n, k).min(bin(n, k + step * d)))
        .sum();
    let strings: i64 = (0..=n / 2)
        .map(|k| {
            (bin(n, k) - if k < step { 0 } else { bin(n, k - step) })
                * ((n - 2 * k) / step + 1).saturating_sub(d) as i64
        })
        .sum();
    assert_eq!(direct, strings);
    direct
}
fn main() {
    let mut good = vec![];
    let mut min = (i64::MAX, 0);
    let calc = |m: usize| {
        let mut d = 0;
        let mut mass = 0;
        for i in 0usize..17 {
            if m >> (i.min(16 - i)) & 1 == 0 {
                d += 1;
            } else {
                mass += bin(16, i);
            }
        }
        let generic = 65536 * mass;
        let null = 65536 * rank(16, d, 1);
        let origin = rank(32, d, 2);
        assert!(generic >= null && null >= origin);
        assert_eq!(generic == null, m & (m + 1) == 0);
        (generic, null, origin, d)
    };
    for m in 1..511 {
        let (g, n, o, d) = calc(m);
        let (a, b, c, e) = calc(511 - m);
        assert_eq!((g + a, d + e), (1i64 << 32, 17));
        assert!(n + b < g + a);
        if g == n {
            good.push(m);
            println!(
                "mask {m}, degree {d}, generic=null {n}, origin {o}, opposite null loss {}",
                a - b
            );
        }
        min = min.min((g - o, m));
        if m == 4 {
            assert_eq!(n / 65536, 2);
            assert_eq!(g / 65536, 240);
        }
        if m == 2 {
            println!("mask 2 generic {g} null {n} origin {o}, opposite null {b}, origin {c}");
        }
    }
    assert_eq!(good.len(), 8);
    println!("510 minimal filters verified. Smallest origin loss and mask {min:?}. No complementary pair is exact at nonzero null.");
}
