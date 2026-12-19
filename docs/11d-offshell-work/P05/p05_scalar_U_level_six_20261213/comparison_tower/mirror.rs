// Independent extremal-height tests after the branching sieve.
#[allow(dead_code)]
mod census {
    include!("branches.rs");
    pub fn cases() -> Vec<(i32, [i32; 8], i32, i32)> {
        let mut v = vec![];
        scan(7, 34, [0; 8], &mut v);
        v.sort();
        v
    }
}
fn main() {
    let cases = census::cases();
    assert_eq!(cases[0], (12, [2, 1, 1, 0, 0, 0, 0, 0], 1, 0));
    assert_eq!(cases[1], (24, [4, 2, 2, 0, 0, 0, 0, 0], 2, 0));
    assert_eq!(cases.len(), 12);
    for &(_, v, _, b) in &cases[2..] {
        assert_eq!(b, 1);
        assert_eq!(&v[3..], &[1, 1, 0, 0, 0]);
    }
    let mut f = [0; 21];
    for mask in 0u32..64 {
        f[((mask & 31).count_ones() * 3 + (mask >> 5) * 5) as usize] += 1;
    }
    assert_eq!((f[0], f[1], f[2], f[3], f[4]), (1, 0, 0, 5, 0));
    let mut allowed = vec![];
    for d15 in 0..=1 {
        for d10 in d15..=1 {
            allowed.push((1 - d15, 1 - d15 - d10));
        }
    }
    assert!(!allowed.contains(&(0, 0)));
    println!("Allowed differences at 20,15 by Q_top on N: {allowed:?}");
    // The only shifts with both ten-type heights in [-20,0].
    for t in -4..=-3 {
        let p = |h| {
            if h == 5 * t + 4 || h == 5 * t + 11 {
                10
            } else {
                0
            }
        };
        let j = |h| p(h) - p(-20 - h);
        let a = f[0] * j(-4) + f[3] * j(-1);
        assert_eq!(a, if t == -4 { -10 } else { 10 });
        println!("t={t}: contrast at 16 = {a}, required 0");
    }
    // Two small packets, after removing reflected pairs outside the interval.
    for a in 0..=2 {
        let c = 2 * a - 2;
        assert!(!allowed.contains(&(c, 0)));
    }
    println!(
        "No surviving branch through 34; k >= 36, hK >= {}, hM >= {}, hA >= {}",
        36 * 64,
        36 * 64 - 78,
        36 * 64 - 78 - 341
    );
}
