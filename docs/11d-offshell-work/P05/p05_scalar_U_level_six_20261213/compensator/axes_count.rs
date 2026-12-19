fn main() {
    let cols = include_str!("axes.log");
    let ext = include_str!("boost8_audit.log");
    for a in 0..16 {
        if a >= 8 {
            assert!(cols.contains(&format!("color {a} axes rank 1920 ")));
            continue;
        }
        for (id, bank) in [("1050", cols), ("44+495", cols), ("4125", ext)] {
            assert!(bank
                .lines()
                .any(|s| s.starts_with(&format!("{a} {id} inputs "))
                    && s.ends_with("rank 1920 of 1920")));
        }
    }
    let w = include_str!("axes_weight.log");
    for id in ["1050", "44+495"] {
        assert!(w
            .lines()
            .any(|s| s.starts_with(&format!("zero weight {id} signed "))
                && s.ends_with("rank 320/320")));
    }
    assert!(include_str!("boost8.log").contains("combined rank 320/320"));
    assert!(w.contains("k=2, target 1, rank 212/212"));
    for (i, n) in [1088, 768].iter().enumerate() {
        assert!(w.contains(&format!("k=3, target {i}, rank {n}/{n}")));
        let d = include_str!("triples.log").lines().nth(i).unwrap();
        assert!(
            d.contains(&format!("{n} columns, Gram determinant ")) && !d.contains("determinant 0 ")
        );
    }
    let mut cuts = [0; 4];
    let mut left = [0; 4];
    for l in include_str!("cascade.log")
        .lines()
        .filter(|s| s.starts_with("left "))
    {
        let v = l
            .split(|c: char| !c.is_ascii_digit())
            .filter(|x| !x.is_empty())
            .map(|t| t.parse::<usize>().unwrap())
            .collect::<Vec<_>>();
        let x = &v[2..];
        let r = v[0];
        let k = match r {
            5 => 0,
            6 if x[5] == 0 => 1,
            6 if x[6] == 0 => 2,
            6 if x[8] == 0 => 3,
            _ => {
                println!("{l}");
                left[r - 5] += 1;
                continue;
            }
        };
        cuts[k] += 1;
    }
    println!(
        "ordered cuts triple, 1050, 770, 4125: {cuts:?}, remaining {left:?} total {}",
        left.iter().sum::<usize>()
    );
    assert_eq!(left, [0, 5, 2, 1]);
    assert_eq!(cuts.iter().sum::<usize>(), 30);
}
