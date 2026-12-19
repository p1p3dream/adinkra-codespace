fn main() {
    let log = include_str!("../decision.log");
    let field = |key: &str| -> u64 {
        log.split_whitespace()
            .find_map(|x| x.strip_prefix(key))
            .unwrap()
            .parse()
            .unwrap()
    };
    let n = field("transverse_seed_orbit=");
    let s = 1u64 << 16;
    assert_eq!(field("simple_normal_factors="), 256);
    assert_eq!(n, field("units=") + 256);
    assert_eq!(n % s, 0);
    let mut ok = vec![];
    for r in 0..=n / s {
        let a = r * s;
        // numerator of chi*(1-chi) with denominator n^2
        if a * (n - a) == 0 {
            ok.push(r)
        }
    }
    assert_eq!(ok, [0, 128]);
    println!(
        "trace: n={n} copy={s} allowed ranks in copies={ok:?} excluded intermediate ranks=127"
    );
}
