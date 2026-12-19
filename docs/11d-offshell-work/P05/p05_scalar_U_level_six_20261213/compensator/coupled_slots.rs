fn main() {
    let a = [13u32, 15, 22, 26, 28, 29, 30, 31];
    let z = include_str!("coupled_skew.log")
        .lines()
        .last()
        .unwrap()
        .split(|c: char| !c.is_ascii_digit())
        .filter_map(|s| s.parse::<u32>().ok())
        .collect::<Vec<_>>();
    let mut count = [0; 9];
    let mut sample = [None; 9];
    for &x in &a {
        for &y in &a {
            if x & y & 1 != 0 {
                continue;
            }
            for &p in &z {
                for &q in &z {
                    if p & q & 240 != 0 {
                        continue;
                    }
                    let mut excess = 0;
                    for t in 0..4 {
                        let used =
                            (x >> (t + 1) & 1) + (y >> (t + 1) & 1) + (p >> t & 1) + (q >> t & 1);
                        excess += used.saturating_sub(2);
                    }
                    let i = excess as usize;
                    count[i] += 1;
                    if sample[i].is_none() {
                        sample[i] = Some((x, y, p, q))
                    }
                }
            }
        }
    }
    println!("counts by necessary overlap {count:?} samples {sample:?}");
}
