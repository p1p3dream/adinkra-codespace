use std::collections::BTreeMap as Map;
type W = [i32; 5];
fn caps(file: &str) -> Map<W, [i32; 3]> {
    let s = std::fs::read_to_string(file).unwrap();
    let mut m = Map::new();
    for l in s.lines().filter(|s| s.starts_with("caps ")) {
        let v = l[6..]
            .split(|c: char| !c.is_ascii_digit() && c != '-')
            .filter(|s| !s.is_empty())
            .map(|s| s.parse::<i32>().unwrap())
            .collect::<Vec<_>>();
        assert_eq!(v.len(), 8);
        let w: W = v[..5].try_into().unwrap();
        assert!(w[..4].windows(2).all(|z| z[0] >= z[1]) && w[3] >= w[4].abs());
        assert!(m.insert(w, [v[5], v[6], v[7]]).is_none());
    }
    assert_eq!(m.len(), 382);
    assert!(s.contains("main dim 248578046 multiplicities 2002, upper kernel 0"));
    m
}
fn check(m: &Map<W, [i32; 3]>) -> bool {
    let mut a = [0; 3];
    for (&w, &v) in m {
        if v.iter().any(|n| *n < 0) || v[2] != 0 || v[1] != i32::from(w.map(i32::abs) == [6; 5]) {
            return false;
        }
        let mut u = w;
        u[4] *= -1;
        if m.get(&u) != Some(&v) {
            return false;
        }
        for i in 0..3 {
            a[i] += v[i]
        }
    }
    a == [154, 2, 0]
}
fn main() {
    let m = caps("c137_cartan.log");
    assert_eq!(m, caps("c137_alt.log"));
    assert!(check(&m));
    let mut bad = m.clone();
    bad.remove(&[6; 5]);
    assert!(!check(&bad));
    let mut bad = m.clone();
    bad.get_mut(&[6; 5]).unwrap()[2] = 1;
    assert!(!check(&bad));
    for b in ["cartan", "alt"] {
        for (s, n) in [("jc", 4), ("j137", 8)] {
            let t = std::fs::read_to_string(format!("{s}_{b}.log")).unwrap();
            assert!(
                t.contains("weights=29")
                    && t.contains("vars 1693,")
                    && t.contains("main dim 68804 multiplicities 36, upper kernel 0")
            );
            assert_eq!(
                t.lines().filter(|s| s.starts_with("constraint:")).count(),
                n
            );
        }
    }
    println!("382 signed caps agree, totals 154 2 0; J intersections vanish on 29 types. Omission and joint-rank mutations rejected.");
    // Cross-check at extreme weights from the actual upper character of ker G.
    let mut max = 0;
    for l in include_str!("g_char.txt").lines() {
        let v: Vec<i32> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        assert!(v[5] > 0);
        max = max.max(v[..4].iter().sum::<i32>());
    }
    let mut f = Map::<W, i32>::new();
    let letters: Vec<W> = (0usize..32)
        .filter(|u| u.count_ones() % 2 == 0)
        .map(|u| std::array::from_fn(|i| if u >> i & 1 == 0 { -1 } else { 1 }))
        .collect();
    for mask in 0..65536 {
        let mut w = [0; 5];
        for (i, u) in letters.iter().enumerate() {
            if mask >> i & 1 == 1 {
                for j in 0..5 {
                    w[j] += u[j]
                }
            }
        }
        *f.entry(w).or_default() += 1;
    }
    let top = f.keys().map(|w| w[..4].iter().sum::<i32>()).max().unwrap();
    assert_eq!(top, 12);
    assert!(top + max < 36);
    println!("ker G cap {max} plus opposite {top}");
    // At grade 12, SL4 trivial multiplicity by A3 Weyl denominator.
    let mut alt = Map::<i32, i32>::new();
    let mut perms = 0;
    for code in 0..256 {
        let p: [i32; 4] = std::array::from_fn(|i| code >> (2 * i) & 3);
        let mut s = 1;
        for i in 0..4 {
            for j in 0..i {
                s *= (p[i] - p[j]).signum()
            }
        }
        if s == 0 {
            continue;
        }
        perms += 1;
        for j in -16..=16 {
            let v = [3 + 2 * p[0], 1 + 2 * p[1], -1 + 2 * p[2], -3 + 2 * p[3], j];
            *alt.entry(j).or_default() += s * f.get(&v).copied().unwrap_or(0);
        }
    }
    alt.retain(|_, c| *c != 0);
    assert_eq!(perms, 24);
    assert_eq!(alt, Map::from([(-3, 1), (3, 1)]));
    println!("top SL4 trivial by last weight {alt:?}; paired cap gives 99999=1 and 99997=0 if positive last sign present");
}
