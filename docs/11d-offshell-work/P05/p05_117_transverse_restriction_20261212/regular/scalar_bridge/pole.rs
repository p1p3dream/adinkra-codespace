// Exact numerator of 2^16 times the diagonal Fock projector in the occupation signs.
fn choose(n: usize, r: usize) -> i64 {
    if r > n {
        return 0;
    }
    (0..r).fold(1, |v, i| v * (n - i) as i64 / (i + 1) as i64)
}
fn k(n: usize, r: usize) -> i64 {
    (0..=r)
        .map(|i| (-1i64).pow(i as u32) * choose(n, i) * choose(16 - n, r - i))
        .sum()
}
fn main() {
    let mut f: Vec<i64> = (0u32..65536)
        .map(|i| {
            if matches!(i.count_ones(), 3 | 13) {
                1
            } else {
                0
            }
        })
        .collect();
    for j in 0..16 {
        for i in 0..65536 {
            let mask = 1 << j;
            if i & mask == 0 {
                let (a, b) = (f[i], f[i | mask]);
                f[i] = a + b;
                f[i | mask] = a - b;
            }
        }
    }
    let c: Vec<i64> = (0..=16).map(|j| k(j, 3) + k(j, 13)).collect();
    for (i, &x) in f.iter().enumerate() {
        assert_eq!(x, c[i.count_ones() as usize]);
    }
    let eval = |v: &[i64], i: usize| -> i64 { (0..=16).map(|j| k(i, j) * v[j]).sum() };
    for i in 0..=16 {
        assert_eq!(eval(&c, i), if i == 3 || i == 13 { 65536 } else { 0 });
    }
    assert_eq!(c[16], -1120);
    assert_eq!(c[0], 1120);
    for j in (1..16).step_by(2) {
        assert_eq!(c[j], 0);
    }
    for scale in [0, -1] {
        let mut mutation = c.clone();
        mutation[16] *= scale;
        assert!((0..=16).all(|i| eval(&mutation, i) != eval(&c, i)));
    }
    println!("coefficients /65536: {:?}", c);
    println!("top=-1120/65536; radical scale exponent=-16; normal pole=8; deletion and sign mutations rejected");
}
