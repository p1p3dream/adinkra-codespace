fn main() {
    let a = [13u32, 15, 22, 26, 28, 29, 30, 31];
    let skew = include_str!("coupled_skew.log")
        .lines()
        .last()
        .unwrap()
        .split(|c: char| !c.is_ascii_digit())
        .filter_map(|s| s.parse::<u32>().ok())
        .collect::<Vec<_>>();
    let gram = include_str!("coupled.log")
        .lines()
        .skip(2)
        .map(|s| {
            s.chars()
                .filter(|&c| c != ' ')
                .enumerate()
                .map(|(i, c)| if c == '.' { 0 } else { 1u32 << i })
                .sum::<u32>()
        })
        .collect::<Vec<_>>();
    assert_eq!(gram.len(), 50);
    let mut z = skew.clone();
    z.retain(|u| gram.iter().any(|v| u & v == *v));
    println!("{} joined masks", z.len());
    let mut count = [0; 9];
    let mut no20 = [0; 9];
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
                    if p != 20 && q != 20 {
                        no20[i] += 1
                    }
                    if i == 0 && x < y {
                        println!("no forced sharing {x} {y} {p} {q}")
                    }
                }
            }
        }
    }
    println!("counts by necessary overlap {count:?}, no 20 {no20:?}");
}
