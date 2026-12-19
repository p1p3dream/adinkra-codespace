fn main() {
    let file = |p: &str| std::fs::read_to_string(p).unwrap();
    let prior = file("plane36960.log");
    let selected = file("exception.log");
    let mut seen = std::collections::BTreeSet::new();
    let mut lines = 0;
    let mut rem = vec![];
    for bit in 0..2 {
        for l in file(&format!("cartanc-{bit}.log"))
            .lines()
            .filter(|l| l.starts_with('['))
        {
            let (a, z) = l.split_once("] ").unwrap();
            let w = format!("{a}] ");
            let read = |s: &str| {
                s.split_whitespace()
                    .filter_map(|x| x.parse::<i64>().ok())
                    .collect::<Vec<_>>()
            };
            let lookup = |s: &str| {
                let v = s
                    .lines()
                    .filter_map(|t| t.strip_prefix(&w))
                    .collect::<Vec<_>>();
                assert_eq!(v.len(), 1);
                read(v[0])
            };
            assert!(seen.insert(w.clone()));
            let d = read(z);
            let p = lookup(&prior);
            assert_eq!(d[0], p[0]);
            assert_eq!(d[1] - d[5], p[1]);
            if [
                "[4, 2, 2, 2, 2] ",
                "[4, 4, 4, 0, 0] ",
                "[5, 3, 1, 1, 1] ",
                "[5, 3, 3, 1, 1] ",
                "[6, 2, 2, 0, 0] ",
            ]
            .contains(&w.as_str())
            {
                let r = if d[3] == 0 {
                    d[1]
                } else {
                    rem.push(w.clone());
                    let e = lookup(&selected);
                    assert_eq!(e[0], p[0]);
                    e[1]
                };
                assert!(r >= p[1]);
                println!("{w}required {} certified {r}", p[1]);
            }
            lines += 1;
        }
    }
    assert_eq!(lines, 166);
    assert_eq!(rem.len(), 2);
    println!("B plus C reaches all {lines} bounds; 5:1 plus C closes all five exceptions");
}
