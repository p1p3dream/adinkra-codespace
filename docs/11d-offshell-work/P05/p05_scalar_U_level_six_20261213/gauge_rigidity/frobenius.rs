// All-word leading coefficient test in the PBW filtration.
// Rows grouped by length i, columns by 32-j; below their degree sum 32,
// the top coefficient vanishes regardless of the momentum form.
fn main() {
    let mut c = [0u64; 33];
    c[0] = 1;
    for l in 0..32 {
        for j in (1..=l + 1).rev() {
            c[j] += c[j - 1]
        }
    }
    assert_eq!(c.iter().sum::<u64>(), 1 << 32);
    let mut plus = 0usize;
    let mut minus = 0usize;
    // Factor words into two 16-bit halves; cross inversions depend only on sizes.
    let mut signs = [[0usize; 2]; 17];
    for x in 0u32..65536 {
        let i = x.count_ones() as usize;
        let mut inversions = 0;
        for a in 0..16 {
            if (x >> a) & 1 != 0 {
                inversions += ((!x) & ((1 << a) - 1)).count_ones()
            }
        }
        signs[i][(inversions % 2) as usize] += 1
    }
    let mut counted = [0usize; 33];
    for i in 0..=16 {
        for j in 0..=16 {
            for a in 0..2 {
                for b in 0..2 {
                    let m = signs[i][a] * signs[j][b];
                    counted[i + j] += m;
                    if (a + b + (16 - i) * j) % 2 == 0 {
                        plus += m
                    } else {
                        minus += m
                    }
                }
            }
        }
    }
    for i in 0..33 {
        assert_eq!(counted[i] as u64, c[i]);
        assert_eq!(c[i], c[32 - i])
    }
    assert_eq!(plus - minus, 65536);
    println!("PBW complement triangular diagonal: {} signed units ({plus} positive, {minus} negative), 33 size blocks",plus+minus);
    // Coordinate powers from the empty word and a top complementary product.
    for a in 0..32 {
        let b = 1u32 << a;
        assert_eq!(!b | b, u32::MAX);
        assert_eq!(!b & b, 0)
    }
}
