// List possible nonzero multiplication blocks before projection.
// The spinor is minuscule; its weights are all sign words.
fn main() {
    let cubic = [[3, 3, 1, 1, 1], [3, 3, 3, 3, 3]];
    let quartic = [[4, 4, 0, 0, 0], [4, 4, 2, 2, 2], [4, 4, 4, 4, 4]];
    let mut inc = [0u8; 3];
    for (i, c) in cubic.iter().enumerate() {
        for m in 0..32 {
            let w = std::array::from_fn(|a| c[a] + 1 - 2 * ((m >> a) & 1));
            if let Some(j) = quartic.iter().position(|&q| q == w) {
                inc[j] |= 1 << i
            }
        }
    }
    assert_eq!(inc, [1, 3, 2]);
    println!("possible source masks for 1144,17160,28314: {inc:?}");
    for m in 1..8u8 {
        let s = (0..3)
            .filter(|j| m & (1 << j) != 0)
            .fold(0u8, |a, i| a | inc[i]);
        let t = match m {
            4 | 5 => "Cartan summand",
            6 | 7 => "ambient N",
            _ => "open",
        };
        println!("target {m:03b}, sources {s:02b}: {t}");
    }
}
