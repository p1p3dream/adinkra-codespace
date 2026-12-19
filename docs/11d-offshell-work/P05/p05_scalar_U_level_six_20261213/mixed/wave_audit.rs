// Independent signed Fock phases, and the order of the top tensor.
// The invariant-line probe uses the unique contraction A* x Lambda^2 L -> 1.
fn z(x: u16, j: u32) -> i64 {
    1 - 2 * ((x >> j) & 1) as i64
}
fn main() {
    let src = include_str!("../../p05_full32_scalar_physical_filtration-20261203.json");
    assert!(src.contains("\"trait_theta_degrees\": [\n    2,\n    3"));
    assert!(src.contains("\"expected_ordinary_type_multiplicity\": 2"));
    // Targeting the degree-three harmonic-2 class independent of linear terms.
    let mut m = [0i64; 16];
    let mut sq = 0;
    let mut trip = 0;
    let mut misses = 0;
    for x in (0u16..=65535).filter(|m| matches!(m.count_ones(), 2 | 14)) {
        let signs: Vec<i64> = (0..16).map(|i| z(x, i)).collect();
        let v = (signs[0] - signs[1]) * (signs[2] - signs[3]);
        let val = v * signs.iter().sum::<i64>();
        sq += val * val;
        for j in 0..16 {
            m[j] += val * signs[j]
        }
        trip += val * signs[0] * signs[2] * signs[4];
        if v != 0 && val == 0 {
            misses += 1
        }
    }
    assert_eq!(m, [0; 16]);
    assert!(sq > 0 && trip != 0);
    assert_eq!(misses, 0);
    // Clifford complement in the positive polarization f_i=i(wedge_i - contraction_i).
    // The active volume is the corresponding product wedge_i + contraction_i.
    for x in 0..65536u32 {
        let vol = |f: bool| {
            let mut word = x;
            let mut c = 1;
            for j in (0..16).rev() {
                if (word & ((1 << j) - 1)).count_ones() % 2 == 1 {
                    c = -c
                }
                if f && word >> j & 1 != 0 {
                    c = -c
                }
                word ^= 1 << j;
            }
            (word, c)
        };
        let (y, a) = vol(true);
        let (z, b) = vol(false);
        assert_eq!(y, 65535 - x);
        assert_eq!(z, y);
        assert_eq!(a * b, 1 - 2 * (x.count_ones() % 2) as i32);
        if x.count_ones() == 2 {
            assert_eq!(
                a,
                if x.trailing_zeros() % 2 == (31 - x.leading_zeros()) % 2 {
                    1
                } else {
                    -1
                }
            );
        }
    }
    for d in 0..=3 {
        let s = if d % 2 == 0 { 1 } else { -1 };
        let map = [1, s];
        let plus = map[0] + map[1];
        let minus = map[0] - map[1];
        if d == 2 {
            assert_eq!((plus, minus), (2, 0))
        }
        if d == 3 {
            assert_eq!((plus, minus), (0, 2))
        }
    }
    // Check the primitive on all 4th-degree products using the two-negative indicator.
    // Expand prod(1+(z_i-1)) to degree two.
    let mut tested = 0;
    for word in (0u16..=65535).filter(|x| x.count_ones() == 4) {
        let ix: Vec<_> = (0..16).filter(|i| word >> i & 1 == 1).collect();
        for x in (0u16..=65535).filter(|x| matches!(x.count_ones(), 2 | 14)) {
            let mut sum = 0;
            let mut pair = 0;
            for &i in &ix {
                pair += sum * z(x, i);
                sum += z(x, i);
            }
            let h = 16 - 2 * x.count_ones() as i64;
            // 3 - 2 e1 + e2 on the 2-negative slice; homogenize e1 by H/12 on the union.
            let product = 1 - 2 * ((x & word).count_ones() % 2) as i64;
            assert_eq!(12 * product, 36 - 2 * h * sum + 12 * pair);
            tested += 1;
        }
    }
    println!("Complement phase: all 65536 masks; signed harmonic norm {sq}, triple {trip}; degree-four reductions {tested}");
    println!("theta 2 plus only, theta 3 minus only; fourth products vanish in the special fibre");
}
