// Norms in units of 1/1920 as in the two independent G-row checks.
fn main() {
    let mut back = 0i64;
    let mut n = 0;
    for line in include_str!("ten_top_blades.log")
        .lines()
        .filter(|l| l.starts_with("r 1 "))
    {
        let x = line
            .split(|c: char| !c.is_ascii_digit())
            .filter(|x| !x.is_empty())
            .map(|x| x.parse::<i64>().unwrap())
            .collect::<Vec<_>>();
        let j = x[1] as usize;
        n += 1;
        assert_eq!(j, n);
        let hook = x[4];
        let size = [0, 44, 231, 594, 924][j] * 1920;
        let fwd = 9 * size - hook - back;
        let c = [0, 18, 24, 28, 30];
        let target = size * (5 * c[j] + 108);
        let got = hook * (c[j] - 10) + back * c[j - 1] + fwd * c[(j + 1).min(4)];
        assert_eq!(got, target);
        assert!(fwd > 0);
        assert_ne!(got - 10 * hook, target);
        println!("1920*H{j} back {back} to G{j} {hook} forward/self {fwd}");
        back = fwd;
    }
    assert_eq!(n, 4);
    for r in 0..=4 {
        let mut num = 0i64;
        let mut den = 0i64;
        for m in (0..512u32).filter(|m| m.count_ones() == r) {
            num += (-1i64).pow(r - (m & 1));
            den += 1;
        }
        assert_eq!(9 * num, (-1i64).pow(r) * (9 - 2 * i64::from(r)) * den);
        assert_ne!(num, 0);
    }
    // Evaluate on the one-parameter torus (3,-1,-1,-1) in doubled units.
    let mut spin = vec![];
    for i in 0..16 {
        spin.push(
            (0..4)
                .map(|j| (if i >> j & 1 == 0 { 1 } else { -1 }) * [3, -1, -1, -1][j])
                .sum::<i32>(),
        )
    }
    let v = [0, 6, -6, 2, -2, 2, -2, 2, -2];
    let z = spin
        .iter()
        .flat_map(|a| v.iter().skip(1).map(move |b| a + b))
        .collect::<Vec<_>>();
    let mut peaks = vec![];
    for j in 1..=4 {
        peaks.push(
            (0..512u32)
                .filter(|m| m.count_ones() == j)
                .map(|m| {
                    (0..9)
                        .filter(|i| m >> i & 1 == 1)
                        .map(|i| v[i])
                        .sum::<i32>()
                })
                .max()
                .unwrap(),
        );
    }
    assert_eq!(spin[0], 0);
    assert_eq!(spin[15], 0);
    assert_eq!(z.iter().max(), Some(&12));
    assert_eq!(peaks, [6, 8, 10, 12]);
    println!("unit-spinor torus: Z maximum 12, G peaks {peaks:?}; including G4 removes separation");
}
