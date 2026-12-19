// Scope ledger for the mathematical implications in M5-ROOTS.md.
// Counts are upper bounds. Absence of a witness is NOT an exclusion.
use std::collections::{BTreeMap, BTreeSet};
fn line(s: &str) -> usize {
    s.split_whitespace().next().unwrap()[1..].parse().unwrap()
}
fn main() {
    let src = include_str!("ten_m5flat.log");
    let loc = include_str!("ten_m5local.log");
    let axes = include_str!("ten_m5axes.log");
    let free = include_str!("ten_m5freeaxis.log");
    let res = include_str!("ten_m5residual.log");
    let strings = include_str!("ten_m5strings.log");
    let mut left = BTreeMap::new();
    for (j, s) in src.lines().enumerate() {
        if s.starts_with("k2 ") || s.starts_with("k3 ") {
            left.insert(
                j + 1,
                (s.starts_with("k2 "), s.contains("pure1") && j + 1 != 17),
            );
        }
    }
    assert_eq!(left.len(), 61);
    let mut torus = vec![];
    let mut noroot = vec![];
    let mut axis = vec![];
    for &i in left.keys() {
        let l = loc
            .lines()
            .filter(|s| s.starts_with('L') && line(s) == i)
            .collect::<Vec<_>>();
        assert_eq!(l.len(), 1);
        let l = l[0];
        let f = free
            .lines()
            .filter(|s| s.starts_with('L') && line(s) == i)
            .collect::<Vec<_>>();
        let a = axes.lines().filter(|s| line(s) == i).count();
        let patterns = strings
            .lines()
            .find(|s| line(s) == i)
            .unwrap()
            .split_whitespace()
            .skip(1)
            .collect::<Vec<_>>();
        assert_eq!(a, f.len());
        assert_eq!(a == 0, patterns.is_empty());
        if l.contains("tier0") {
            torus.push(i);
            continue;
        }
        if i == 14 {
            assert!(l.contains("tier2") && l.contains("4, -4, -3, -3, -3"));
            continue;
        }
        assert!(l.contains("tier3") || l.contains("tier4"));
        if a == 0 {
            noroot.push(i)
        }
        if a == 1 && f[0].contains("tier4") {
            axis.push(i);
            assert!(patterns.iter().all(|x| matches!(*x, "00011" | "00022")))
        }
    }
    assert_eq!(torus, vec![5, 34, 39, 60]);
    println!("open with torus identity component after L14 check: {torus:?}");
    for (k, expect) in [(4, 2), (12, 3)] {
        let a = free
            .lines()
            .filter(|s| s.starts_with('L') && line(s) == k)
            .collect::<Vec<_>>();
        assert_eq!(a.len(), expect);
        assert!(a.iter().all(|s| s.contains(if k == 4 {
            "[1, -1, 1, 0, 0]"
        } else {
            "[4, -3, 4, 4, 3]"
        })))
    }
    assert!(strings.contains("L24 01113\n"));
    for i in [33, 46] {
        let s = loc.lines().find(|s| line(s) == i).unwrap();
        assert!(s.contains("1, 5, 2, 1, 1, ["));
        let (h, z, d, p): ([i32; 5], [i32; 5], i32, i32) = if i == 33 {
            ([1, -1, -1, 0, 1], [1, -1, 1, -2, -1], 2, 3)
        } else {
            ([1, -1, 1, -1, 0], [1, -1, -1, 1, -4], 4, 5)
        };
        assert!(axes.contains(&format!("L{i} h={h:?} centre=[{z:?}]")));
        let m = z.map(|x| (x + p / 2).rem_euclid(p) - p / 2);
        assert!(s.contains(&format!("{m:?}")));
        let mut pairs: Vec<_> = (0..5).map(|j| (h[j] * m[j], z[j] * m[j])).collect();
        pairs.sort();
        assert_eq!(pairs, vec![(-1, 1), (-1, 1), (0, -d), (1, 1), (1, 1)]);
    }
    assert_eq!(
        res.lines().map(line).collect::<BTreeSet<_>>(),
        BTreeSet::from([8, 53, 55, 61])
    );
    assert!(res.contains(
        "L61 h=[1, -1, -1, -1, 0] p=5 q=4 r=2 good=[[1, -1, 2, 1, 1], [1, -1, 1, 2, -1]]"
    ));
    let h = [1, -1, -1, -1, 0];
    let z = [0, 0, 1, -1, 2];
    let m: [i32; 5] = [1, -1, 2, 1, 1];
    let mut slopes = vec![];
    for j in 0..5 {
        assert_eq!((h[j] + 3 * z[j] - m[j]).rem_euclid(5), 0);
        if m[j].abs() == 1 {
            slopes.push((m[j] * h[j], m[j] * z[j]))
        }
    }
    assert_eq!(slopes, vec![(1, 0), (1, 0), (-1, -1), (0, 2)]);
    // Numerator over (1-rho^5)^2 is rho^b [a+(2-a)rho^5].
    // After subtraction minus its derivative at rho=1 gives the simple pole times 25.
    for i in -32..=32 {
        for j in -32..=32 {
            let s = (0..)
                .find(|s| 2 * s + j >= 0 && 2 * s + j - i >= 0)
                .unwrap();
            let a = 2 * s + j - i + 1;
            let b = 5 * s + 2 * j - i;
            assert_eq!(5 - 2 * b - 5 * (2 - a), j - 3 * i);
        }
    }
    println!("L33/46 centre speeds, L61 slopes and 4225 Fourier modes checked");
    for (name, ids) in [
        ("start", vec![]),
        ("no root", noroot),
        ("free A1", axis),
        ("all roots free", vec![4, 12]),
        ("alternating", vec![24]),
        ("doublet pole", vec![33, 46]),
        ("derivative pole", vec![61]),
    ] {
        for i in &ids {
            assert!(left.remove(i).is_some());
            println!(
                "after L{i} ({name}): all={} B={}",
                2 + left.len(),
                1 + left.values().filter(|(_, b)| *b).count()
            );
        }
        let mut rows = [2, 0, 0, 1, 0, 0]; // both rank-four general rows, one B only
        for &(two, b) in left.values() {
            rows[1 + two as usize] += 1;
            if b {
                rows[4 + two as usize] += 1
            }
        }
        println!(
            "{name} {ids:?}: k4/3/2={:?} total {} B={:?} total {}",
            &rows[..3],
            rows[..3].iter().sum::<i32>(),
            &rows[3..],
            rows[3..].iter().sum::<i32>()
        );
    }
    for k in [false, true] {
        for pure in [false, true] {
            let a = left
                .iter()
                .filter(|(_, &(two, b))| two == k && (!pure || b))
                .map(|(&i, _)| i)
                .collect::<Vec<_>>();
            println!("k{} Bonly={pure}: {a:?}", if k { 2 } else { 3 })
        }
    }
    let seven = include_str!("ten_m5sevens.log");
    for (i, n) in [(53, 28676), (55, 13689)] {
        let result = seven
            .lines()
            .find(|s| s.starts_with(&format!("L{i} unique ")))
            .unwrap();
        assert!(result.contains(&format!("cases {n} ")) && result.ends_with("left 0"));
        assert_eq!(left.remove(&i), Some((true, false)));
        println!(
            "after L{i} (K=0 pair-top): k2={} k3=8 k4=2 all={} B=13; finite K all=21",
            left.values().filter(|(k, _)| *k).count(),
            left.len() + 2
        );
    }
    let a34 = include_str!("ten_m5a34.log");
    assert!(a34.contains("cases 39074 ") && a34.trim_end().ends_with("left 0"));
    let pre = include_str!("ten_m5torprefix.log");
    let col = include_str!("ten_m5torcols.log");
    for i in [39, 60, 34] {
        assert!(left.contains_key(&i));
        assert!(pre.contains(&format!("L{i} harmonic D26 ")));
        assert!(col.contains(&format!("L{i} columns D32 ")));
    }
    assert!(col.contains("18: [152, 0]") && col.contains("32: [12, 8]"));
    for name in [
        "L34 A1 only",
        "L39,60,34 connected torus prefix and wave rank",
        "L34 connected repeated pole and extra column tests",
    ] {
        println!("after {name} (K=0): k2=9 k3=8 k4=2 all=19 B=13; finite K all=21");
    }
}
