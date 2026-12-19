fn main() {
    let mut singleton = 0u32;
    let mut edges = [0u32; 32];
    for v in include_str!("pure-lines.tsv").lines() {
        let mut mask = 0u32;
        for (i, x) in v.split_whitespace().enumerate() {
            if x != "0" {
                mask |= 1 << i;
            }
        }
        match mask.count_ones() {
            1 => singleton |= mask,
            2 => {
                let i = mask.trailing_zeros() as usize;
                let j = 31 - mask.leading_zeros() as usize;
                edges[i] |= 1 << j;
                edges[j] |= 1 << i;
            }
            _ => (),
        }
    }
    assert_eq!(singleton, u32::MAX);
    for (i, &e) in edges.iter().enumerate() {
        for j in 0..5 {
            assert_ne!(e & (1 << (i ^ (1 << j))), 0)
        }
    }
    println!(
        "32 coordinate lines; all 80 cube edges; {} distinct two-mask supports",
        edges.iter().map(|e| e.count_ones()).sum::<u32>() / 2
    );
}
