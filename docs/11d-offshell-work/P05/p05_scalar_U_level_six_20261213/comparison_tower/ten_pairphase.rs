// Model full split transverse torus and its two orientations.
// Signs label undoubled half spin weights times 2.
fn main() {
    let mut plus = 0;
    for s in 0u32..32 {
        let t = s ^ 31;
        let sgn = if s.count_ones() % 2 == 0 { 1i32 } else { -1 };
        let sum = 5 - 2 * (s.count_ones() as i32);
        assert_eq!(sum.rem_euclid(4), if sgn == 1 { 1 } else { 3 });
        assert_eq!(s.count_ones() + t.count_ones(), 5);
        for u in 0u32..32 {
            let dual = (0..5).all(|j| ((s ^ u) >> j) & 1 == 1);
            assert_eq!(dual, u == t);
        }
        if sgn == 1 {
            plus += 1;
        }
    }
    assert_eq!(plus, 16);
    let mut a = 0;
    let mut b = 0;
    for j in 0u32..(1 << plus) {
        match (1 + j.count_ones()) % 4 {
            0 => a += 1,
            1 => b += 1,
            2 => a -= 1,
            _ => b -= 1,
        }
    }
    assert_eq!((a, b), (0, 256));
    println!(
        "polarization {plus} opposite {plus}, dimension {}, twisted phases {}+{}i and {}-{}i",
        1 << plus,
        a,
        b,
        a,
        b
    );
    let v = [-5i128, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5];
    for x in v {
        for l in v {
            let mut num = 1;
            let mut den = 1;
            for y in v {
                if y != l {
                    num *= x - y;
                    den *= l - y;
                }
            }
            assert_eq!(num, if x == l { den } else { 0 });
        }
    }
    let m: i128 = (1..=5).product();
    println!(
        "121 spectral projector entries; Pf product {m}, square {}",
        m * m
    );
}
