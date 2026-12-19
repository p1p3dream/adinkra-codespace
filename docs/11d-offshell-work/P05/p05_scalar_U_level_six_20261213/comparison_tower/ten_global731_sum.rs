// Independent signed dimension sum, no tables and no intermediate decomposition.
fn weyl<const N: usize>(w: [i64; N], b: bool) -> i128 {
    let mut num = 1i128;
    let mut den = 1i128;
    for i in 0..N {
        let r = 2 * (N - i - 1) as i128 + b as i128;
        let x = r + w[i] as i128;
        if b {
            num *= x;
            den *= r;
        }
        for j in 0..i {
            let s = 2 * (N - j - 1) as i128 + b as i128;
            let y = s + w[j] as i128;
            num *= y * y - x * x;
            den *= s * s - r * r;
        }
    }
    assert_eq!(num % den, 0);
    num / den
}
fn main() {
    let mut rank = 0i128;
    for (h, t) in [(19, [3, 1, 1, 1]), (18, [4, 0, 0, 0]), (18, [2, 2, 2, 0])] {
        let mut v = [0i128; 17];
        let mut sing = 0;
        for m in 0u32..65536 {
            let k = m.count_ones() as usize;
            let mut x = [h - k as i64, t[0], t[1], t[2], t[3]];
            for j in 0..16 {
                if m >> j & 1 == 1 {
                    for a in 0..4 {
                        x[1 + a] += if j >> a & 1 == 1 { 1 } else { -1 };
                    }
                }
            }
            let d = weyl(x, true);
            if d == 0 {
                sing += 1
            }
            v[k] += d;
        }
        let lower: i128 = v.iter().sum();
        let mut upper = 0;
        for x in (t[0]..=h - 8).step_by(2) {
            for y in (t[1]..=t[0]).step_by(2) {
                for z in (t[2]..=t[1]).step_by(2) {
                    for w in (t[3]..=t[2]).step_by(2) {
                        for r in (-t[3]..=t[3]).step_by(2) {
                            upper += weyl([x, y, z, w, r], false);
                        }
                    }
                }
            }
        }
        assert_eq!(upper * 65536, lower);
        assert_eq!(upper, weyl([h - 8, t[0], t[1], t[2], t[3]], true));
        println!(
            "{t:?} singular terms {sing}, contributions {v:?} lower {lower}, upper {upper} units"
        );
        rank += lower;
    }
    assert_eq!(rank, 47913697280);
    println!(
        "rank {rank}; units {}; retained rank {}",
        rank / 65536,
        5146i128 * (1i128 << 32) - rank
    );
}
