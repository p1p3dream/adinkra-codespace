fn main() {
    for source in [include_str!("layer.log"), include_str!("layer_audit.log")] {
        for id in ["36", "84", "44+495", "231", "1050"] {
            let good = source
                .lines()
                .filter(|l| {
                    let mut s = l.split_whitespace();
                    let x = s.next().unwrap();
                    (if x == "case" { s.next().unwrap() } else { x }) == id
                        && l.contains(" rank 4096 ")
                        && l.matches("256").count() == 16
                })
                .count();
            assert_eq!(good, 1);
        }
    }
    let mut total = [0; 4];
    let mut left = [0; 4];
    let mut rule = [0; 3];
    let mut after = [0; 4];
    let mut extra = [0; 4];
    for line in include_str!("one_side.log")
        .lines()
        .filter(|l| l.starts_with("pass "))
    {
        let z = line
            .split(|c: char| !c.is_ascii_digit())
            .filter(|s| !s.is_empty())
            .map(|s| s.parse::<usize>().unwrap())
            .collect::<Vec<_>>();
        let v = &z[1..];
        let mut levels = [0; 17];
        let mut r = 0;
        for (i, (e, h)) in [
            (0, 0),
            (1, 1),
            (2, 2),
            (3, 3),
            (5, 3),
            (4, 4),
            (4, 4),
            (6, 4),
            (8, 4),
            (5, 5),
            (7, 5),
            (6, 6),
            (8, 6),
            (7, 7),
            (8, 8),
        ]
        .into_iter()
        .enumerate()
        {
            if v[i] != 0 {
                levels[e] = 1;
                levels[16 - e] = 1;
                r = r.max(h);
            }
        }
        let k = 8 - r;
        if (0..=k).all(|j| levels[j..=16 - j].iter().filter(|x| **x == 0).count() > k - j) {
            continue;
        }
        total[r - 5] += 1;
        if r == 8 && z[0] != 65535 {
            continue;
        }
        if r == 7 {
            if v[6] < 2 {
                rule[0] += 1;
                continue;
            }
            if v[2] < 2 {
                rule[1] += 1;
                continue;
            }
            if v[5] == 0 {
                rule[2] += 1;
                continue;
            }
            println!("unresolved at seven {line}");
        }
        left[r - 5] += 1;
        let cut = match r {
            6 if v[2] == 0 => Some(0),
            6 if v[3] == 0 => Some(1),
            6 if v[5] + v[6] == 0 => Some(2),
            5 if v[3] + v[5] == 0 => Some(3),
            _ => None,
        };
        if let Some(i) = cut {
            extra[i] += 1;
        } else {
            after[r - 5] += 1;
            println!("left {r} {line}");
        }
    }
    println!("after width {total:?}, cuts at seven ordered 770,120,1050 {rule:?}; left {left:?} total {}",left.iter().sum::<usize>());
    assert_eq!(total, [16, 36, 53, 36]);
    assert_eq!(left, [16, 36, 2, 1]);
    println!(
        "new cuts {extra:?}, remaining {after:?} total {}",
        after.iter().sum::<usize>()
    );
}
