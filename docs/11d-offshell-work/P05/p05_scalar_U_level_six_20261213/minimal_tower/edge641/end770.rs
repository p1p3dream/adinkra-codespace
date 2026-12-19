fn z(s: &str) -> Vec<i64> {
    s.split(|x: char| !x.is_ascii_digit())
        .filter_map(|n| n.parse().ok())
        .collect()
}
fn main() {
    let mut v = vec![];
    for l in include_str!("../window_audit.log")
        .lines()
        .filter(|l| l.starts_with("unchecked "))
    {
        let a = z(l);
        if a[4] != 3 {
            v.push(a);
        }
    }
    assert_eq!(v.len(), 4);
    let mut scalar = 0;
    let mut spin = 0;
    for t in &v {
        let m = t[0];
        let c = &t[1..];
        if c[4] == 1 {
            assert_eq!(&c[1..], &[2, 2, 1, 1, 0, 0, 0, 0, 2, 0, 0]);
            assert_eq!(m, 759 + c[0]);
            // N2 = 2 singlets + 8 + 8 = 2 vectors.
            let w = [2, 4, 3, 3, 2];
            assert_eq!(
                w.iter()
                    .zip([1, 9, 36, 84, 126])
                    .map(|(a, b)| a * b)
                    .sum::<i32>(),
                120 + 2 * 256 + 18
            );
            assert_eq!([w[2], w[3]], [3, 3]);
            scalar += 1;
        } else {
            assert_eq!(c, &[3, 1, 0, 0, 0, 0, 1, 0, 1, 1, 0, 0]);
            assert_eq!(m, 763);
            let cap = [2, 1, 1, 1, 2];
            assert_eq!(
                cap.iter()
                    .zip([1, 9, 36, 84, 126])
                    .map(|(a, b)| a * b)
                    .sum::<i32>(),
                256 + 1 + 56 + 70
            );
            let mut before = 0;
            let mut after = 0;
            for l in 0u32..32 {
                for r in 0u32..32 {
                    if [l, r]
                        .iter()
                        .any(|&s| s.count_ones() < 3 || (s & 28).count_ones() < 2)
                    {
                        continue;
                    }
                    if (0..5usize).any(|i| (l >> i & 1) + (r >> i & 1) > cap[i] as u32) {
                        continue;
                    }
                    before += 1;
                    if [l, r].iter().all(|s| s & 1 == 0 || s & 12 == 12) {
                        after += 1;
                    }
                }
            }
            println!("last spinor: {before} pairs before singlet condition, {after} after");
            assert!(before > 0 && after == 0);
            spin += 1;
        }
    }
    // h0 w0+h1 w1+h4 w4 = (1,1,1).
    let table = z(include_str!("channels.log").lines().next().unwrap());
    assert_eq!(table, [1, 0, 0, 1, 0, 1, 0, 4, 1, 0, 4, 7, 14, 8, 7]);
    for j in 0..3 {
        assert_eq!(-7 * table[j] + table[3 + j] + table[12 + j], 8);
    }
    assert_eq!(table[7] * table[11] - table[8] * table[10], 24);
    let mut target = vec![];
    for r in [2u32, 3] {
        let mut w = vec![];
        for s in [0u32, 1, 4] {
            let a = (1u32 << s) - 1;
            w.push(
                (0u32..512)
                    .filter(|x| x.count_ones() == r)
                    .map(|b| (-1i64).pow(s * r - (a & b).count_ones()))
                    .sum::<i64>(),
            );
        }
        target.push(w);
    }
    println!("grade 0 conjugation columns {target:?}, target [15,-1,-1]");
    assert!(target.iter().all(|w| w[0] != -15 * w[1]));
    assert_eq!((scalar, spin), (3, 1));
    println!(
        "all four removed, necessary dim N >= 770, field rank >= {}",
        770 * 65536
    );
}
