// Enumerate the local rank choices independently per shared low type.
// V masks are recovered from the printed grade lists, not decimal IDs.
fn main() {
    let s = include_str!("support_jet.log").lines().last().unwrap();
    let v = s
        .split('[')
        .skip(2)
        .map(|a| {
            a.split(']')
                .next()
                .unwrap()
                .split(", ")
                .map(|i| 1u32 << i.parse::<u32>().unwrap())
                .sum::<u32>()
        })
        .collect::<Vec<_>>();
    let z = include_str!("coupled_skew.log")
        .lines()
        .last()
        .unwrap()
        .split(|c: char| !c.is_ascii_digit())
        .filter_map(|s| s.parse::<u32>().ok())
        .collect::<Vec<_>>();
    let mut before = 0;
    let mut after = 0;
    let mut free = 0;
    let mut common = 0;
    let mut patterns = [0usize; 2];
    for x in &v {
        for y in &v {
            if x & y & 1 != 0 {
                continue;
            }
            for p in z.iter().filter(|&&p| p & 16 == 0) {
                let mut counts = [1usize; 2];
                for r in 1..=4 {
                    let left = (x >> (r) & 1) + u32::from(r == 3);
                    let right = (y >> (r) & 1) + (p >> (r - 1) & 1);
                    let mut choices = [0; 2];
                    for l in left.min(1)..=left {
                        for q in right.min(1)..=right {
                            if l + q <= 2 {
                                choices[0] += 1;
                                if l == left || v.contains(&(x ^ (1 << 3))) {
                                    choices[1] += 1
                                }
                            }
                        }
                    }
                    for i in 0..2 {
                        counts[i] *= choices[i];
                    }
                }
                for i in 0..2 {
                    patterns[i] += usize::from(counts[i] > 0)
                }
                before += counts[0];
                after += counts[1];
                if x & 8 == 0 {
                    free += counts[0]
                } else if v.contains(&(x ^ 8)) {
                    common += counts[1]
                }
            }
        }
    }
    assert_eq!(patterns, [1344, 490]);
    assert_eq!([before, after], [1974, 532]);
    println!("local product check {patterns:?}, {before} to {after}; by V grade-3 presence: absent {free}, present with allowed deletion {common}, present requiring separate copy {}",after-common-free);
}
