//! Exact divisibility tags for the authenticated three-prime raw stream.

#[inline]
pub(crate) fn presence<const A: u32, const B: u32, const C: u32>(value: i128) -> u8 {
    let magnitude = value.unsigned_abs();
    if magnitude == 0 {
        return 0;
    }
    let min = A.min(B).min(C);
    if magnitude < u128::from(min) {
        return 7;
    }
    if let Ok(v) = u64::try_from(magnitude) {
        return u8::from(v % u64::from(A) != 0)
            | (u8::from(v % u64::from(B) != 0) << 1)
            | (u8::from(v % u64::from(C) != 0) << 2);
    }
    u8::from(magnitude % u128::from(A) != 0)
        | (u8::from(magnitude % u128::from(B) != 0) << 1)
        | (u8::from(magnitude % u128::from(C) != 0) << 2)
}

#[cfg(test)]
mod tests {
    use super::presence;
    const P: [u32; 3] = [1_073_741_783, 1_073_741_723, 1_073_741_719];
    fn check(z: i128) {
        let expected = P.iter().enumerate().fold(0, |m, (j, &p)| {
            m | (u8::from(z.rem_euclid(i128::from(p)) != 0) << j)
        });
        assert_eq!(presence::<{ P[0] }, { P[1] }, { P[2] }>(z), expected);
    }
    #[test]
    fn signed_prime_and_word_boundaries() {
        let [a, b, c] = P.map(i128::from);
        for x in [
            0, 1, a - 1, a, b, c, a * b, a * b * c, (a * b * c) << 35,
            i128::from(i32::MAX), i128::from(i64::MAX), i128::from(u64::MAX),
            1i128 << 64, i128::MAX,
        ] {
            for d in -1..=1 {
                if let Some(x) = x.checked_add(d) {
                    check(x);
                    check(-x);
                }
            }
        }
        check(i128::MIN);
    }
    #[test]
    fn mixed_exact_coefficient_stream() {
        let mut x = 0xbd7c_82f3_b8a7_8521_8d4f_91a3_6321_c5d7_u128;
        for j in 0..100_000 {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 43;
            match j % 4 {
                0 => check(x as i128),
                1 => check(i128::from(x as i64)),
                2 => check(i128::from(x as i32) * i128::from(P[j % 3])),
                _ => check(((x as i128) >> 36) * i128::from(P[j % 3])),
            }
        }
    }
}
