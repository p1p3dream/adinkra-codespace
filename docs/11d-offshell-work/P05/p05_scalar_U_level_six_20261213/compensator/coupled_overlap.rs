// Bit r of s flags a common copy on the same side in grade r+1.
fn main() {
    let v = [13u32, 15, 22, 26, 28, 29, 30, 31];
    let z = include_str!("coupled_control.log");
    assert!(z.contains("68 exact survivors"));
    let h = include_str!("coupled_skew.log")
        .lines()
        .last()
        .unwrap()
        .split(|c: char| !c.is_ascii_digit())
        .filter_map(|s| s.parse::<u32>().ok())
        .collect::<Vec<_>>();
    let mut total = [0usize; 6];
    let mut changed = std::collections::BTreeSet::new();
    let mut viable = std::collections::BTreeSet::new();
    for &p in &h {
        if p & 16 != 0 {
            continue;
        }
        for &x in &v {
            for &y in &v {
                if x & y & 1 != 0 {
                    continue;
                }
                let mut before = false;
                let mut after = false;
                for a in [0u32, 4] {
                    if a & !(x >> 1) != 0 {
                        continue;
                    }
                    for b in 0u32..16 {
                        if b & !((y >> 1) & p) != 0 {
                            continue;
                        }
                        let fits = (0..4).all(|r| {
                            let l = ((x >> (1 + r)) & 1) + ((4u32 >> r) & 1) - ((a >> r) & 1);
                            let m = ((y >> (1 + r)) & 1) + ((p >> r) & 1) - ((b >> r) & 1);
                            l + m <= 2
                        });
                        if !fits {
                            continue;
                        }
                        before = true;
                        total[0] += 1;
                        if a == 4 {
                            total[1] += 1
                        }
                        if !v.contains(&(x & !(a << 1))) {
                            continue;
                        }
                        after = true;
                        total[2] += 1;
                        if a == 4 {
                            total[3] += 1;
                            viable.insert(x);
                        }
                    }
                }
                if before {
                    total[4] += 1
                }
                if after {
                    total[5] += 1
                } else if before {
                    changed.insert((x, y, p));
                }
            }
        }
    }
    assert_eq!(viable.into_iter().collect::<Vec<_>>(), vec![30]);
    println!("ordered with mask 20 first: line configurations {} -> {}, sharing G3 on that side {} -> {}; support quadruples {} -> {}, removed {}",total[0],total[2],total[1],total[3],total[4],total[5],changed.len());
    let mut explicit = 0;
    for (x, y, p) in changed {
        if explicit < 4 {
            println!("eliminated V masks {x},{y} Z masks 20,{p}");
            explicit += 1
        }
    }
}
