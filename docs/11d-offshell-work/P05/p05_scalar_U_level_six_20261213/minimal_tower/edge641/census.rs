use std::collections::{BTreeMap, BTreeSet};
fn numbers(s: &str) -> Vec<usize> {
    s.split(|c: char| !c.is_ascii_digit())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse().unwrap())
        .collect()
}
fn main() {
    let tables = [
        include_str!("../peaks.log"),
        include_str!("../third_profile.log"),
    ];
    let dims = [1, 10, 32, 45, 54, 120, 210, 210, 252, 288, 320];
    let mut peak = vec![];
    for tab in tables {
        let mut lines = tab.lines();
        for (j, d) in dims.iter().enumerate() {
            let t = numbers(lines.next().unwrap());
            assert_eq!(t[0], j);
            assert_eq!(t[6], *d);
        }
        while let Some(tag) = lines.next() {
            let t = numbers(tag);
            peak.push((
                t[0],
                t[1],
                numbers(lines.next().unwrap().split("],65x").next().unwrap()),
            ));
        }
    }
    let mut peak = peak.into_iter();
    let mut all = BTreeSet::new();
    let mut counts = BTreeMap::<&str, usize>::new();
    let mut open = vec![];
    for (src, lo, hi, t, n) in [
        (include_str!("../small_audit.log"), 0, 321, 116512, 1),
        (include_str!("../next.log"), 322, 440, 436332, 4),
        (include_str!("../more.log"), 441, 560, 1515713, 31),
        (include_str!("../third.log"), 561, 659, 3315109, 74),
    ] {
        let end = numbers(src.lines().last().unwrap());
        assert_eq!(end[if lo == 0 { 0 } else { 1 }..], [hi, t, n]);
        assert_eq!(numbers(src.lines().next().unwrap()), dims);
        let mut count = 0;
        for s in src.lines().filter(|s| s.starts_with("passes ")) {
            let mut v = numbers(s);
            let d = hi - v.pop().unwrap();
            assert!(all.insert(v.clone()) && lo <= d && d <= hi);
            assert_eq!(v.len(), 11);
            assert_eq!(v.iter().zip(dims).map(|(x, y)| x * y).sum::<usize>(), d);
            count += 1;
            let mut face = vec![];
            let mut add = |w: [usize; 4], m: usize| {
                if m > 0 {
                    face.extend(w);
                    face.push(m);
                }
            };
            let zero = [0; 4];
            let (h, reason) = if v[7] > 0 {
                add(zero, v[7]);
                (14, "scalar first")
            } else if v[4] + v[10] > 0 {
                let a = v[4] - v[10];
                let b = v[10];
                let z = v[9];
                add(zero, a);
                add([2, 0, 0, 0], b);
                if b > 0 {
                    assert!(b == 1 && a <= 1 && z == 0);
                    (12, "vector first")
                } else if a > z {
                    (12, "scalar first")
                } else {
                    assert!(a == 1 && z == 1 && v[6] == 0 && v[8] == 0);
                    (12, "scalar mixed 84")
                }
            } else {
                let c = v[9];
                add([1; 4], c);
                assert!(v[6] == 0 && v[8] == 0);
                if c == 2 {
                    assert!(v[1] <= 1 && v[3] == 0 && v[5] == 0);
                    (11, "two copies")
                } else {
                    assert_eq!(c, 1);
                    if v[5] == 0 {
                        assert_eq!(v[3], 0);
                        (11, "large grades")
                    } else if v[5] == 1 {
                        (11, "mixed 432")
                    } else {
                        assert!(v[5] == 2 && v[3] == 2 && v[1] == 0);
                        open.push(d);
                        (11, "open")
                    }
                }
            };
            if d != 321 {
                assert_eq!(peak.next().unwrap(), (d, h, face));
            }
            *counts.entry(reason).or_default() += 1;
            println!("{d} {v:?} {reason}");
        }
        assert_eq!(count, n);
    }
    assert_eq!(peak.next(), None);
    assert_eq!(all.len(), 110);
    assert_eq!(open, [650, 651]);
    println!(
        "{counts:?}; remaining {open:?}; necessary rank >= {}",
        65536 * open[0]
    );
}
