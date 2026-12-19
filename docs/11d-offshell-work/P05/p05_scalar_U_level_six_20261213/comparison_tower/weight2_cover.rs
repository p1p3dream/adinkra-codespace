// Bookkeeping on isotypic row spaces, not a replacement for the family proofs.
use std::collections::BTreeMap;
fn route(a: &BTreeMap<usize, usize>) -> &'static str {
    let on = |i| a[&i] != 0;
    if on(274560) {
        return "G";
    }
    if on(137280) {
        return "R";
    }
    if on(302016) {
        return "J";
    }
    if on(36960) {
        return "AB";
    }
    if !on(4224) {
        return "low";
    }
    if a[&4224] == 3 {
        return "CD-plane";
    }
    if [5280, 28512, 45056, 91520, 160160, 3520]
        .iter()
        .any(|i| on(*i))
    {
        return "single";
    }
    if a[&10240] >= 2 {
        return "T";
    }
    if a[&1408] >= 2 {
        return "H";
    }
    if on(1408) || on(10240) || on(24960) {
        return "pure";
    }
    "isolated"
}
fn main() {
    let mut types = BTreeMap::new();
    for l in include_str!("order2.log")
        .lines()
        .filter(|l| l.contains(" dim="))
    {
        let dim = l
            .split_once("dim=")
            .unwrap()
            .1
            .split_whitespace()
            .next()
            .unwrap()
            .parse::<usize>()
            .unwrap();
        let m = l
            .split_once("multiplicity=")
            .unwrap()
            .1
            .parse::<usize>()
            .unwrap();
        if m != 0 {
            assert!(types.insert(dim, m).is_none());
        }
    }
    assert_eq!(types.len(), 14);
    assert_eq!(types.iter().map(|(d, m)| d * m).sum::<usize>(), 1178528);
    let mut counts = BTreeMap::new();
    let total = types.values().map(|&m| 1usize << m).product::<usize>();
    for word in 1..total {
        let mut x = word;
        let mut slots = BTreeMap::new();
        for (&i, &m) in &types {
            assert!(m <= 2);
            slots.insert(i, x % (1 << m));
            x >>= m;
        }
        let k = route(&slots);
        *counts.entry(k).or_insert(0) += 1;
    }
    assert_eq!(counts.len(), 11);
    assert_eq!(total, 262144);
    println!("{} nonempty patterns: {counts:?}", total - 1);
}
