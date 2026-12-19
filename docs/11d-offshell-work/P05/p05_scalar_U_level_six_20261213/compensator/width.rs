fn main() {
    let mut cuts = std::collections::BTreeMap::new();
    let levels = [0, 1, 2, 3, 5, 4, 4, 6, 8, 5, 7, 6, 8, 7, 8];
    let hh = [0, 1, 2, 3, 3, 4, 4, 4, 4, 5, 5, 6, 6, 7, 8];
    let mut left = vec![];
    for l in include_str!("one_side.log")
        .lines()
        .filter(|s| s.starts_with("pass "))
    {
        let v = l
            .split('[')
            .nth(1)
            .unwrap()
            .trim_end_matches(']')
            .split(", ")
            .map(|t| t.parse::<usize>().unwrap())
            .collect::<Vec<_>>();
        let r = (0..15).filter(|&i| v[i] != 0).map(|i| hh[i]).max().unwrap();
        let y = (0..9)
            .filter(|&j| (0..15).all(|i| levels[i] != j || v[i] == 0))
            .collect::<Vec<_>>();
        // Coverage supplied by one completely missing package at layers 0,6 or 8 must be tested on all packages in those layers.
        let mut f = 0;
        while f <= 8
            && (0..=f).all(|j| {
                y.iter()
                    .filter(|&&a| a >= j)
                    .map(|&a| if a == 8 { 1 } else { 2 })
                    .sum::<usize>()
                    > f - j
            })
        {
            f += 1;
        }
        *cuts.entry((r, f)).or_insert(0) += 1;
        if r + 8 <= 16 - f {
            left.push(l);
        }
    }
    println!("(highest,depth) {cuts:?}, still allowed {}/657", left.len());
    for l in left.iter().take(4) {
        println!("{l}");
    }
}
