use std::collections::BTreeSet;
fn items(s: &str) -> Vec<usize> {
    s.split(|c: char| !c.is_ascii_digit())
        .filter(|t| !t.is_empty())
        .map(|s| s.parse().unwrap())
        .collect()
}
fn main() {
    let mut sum = [0usize; 4];
    let first = include_str!("grade17_jet.log");
    let second = include_str!("grade17.log");
    assert_eq!((first.lines().count(), second.lines().count()), (19, 19));
    let mut seen = BTreeSet::new();
    for (a, b) in first.lines().zip(second.lines()) {
        let u = items(a);
        let v = items(b);
        assert_eq!(&u[..6], &v[..6]);
        assert_eq!(u.len(), 9);
        assert_eq!(v.len(), 7);
        assert_eq!(u[6], 0);
        let mut size = 24;
        for j in 0..4 {
            size /= 1 + (0..j).filter(|&i| v[i] == v[j]).count();
        }
        assert!(seen.insert(v[..4].to_vec()));
        for (i, x) in [u[4], u[7], u[8], v[6]].iter().enumerate() {
            sum[i] += size * x;
        }
        assert_eq!((u[7], u[8]), (v[6], v[6]));
    }
    assert_eq!(sum[0], 2 * 4 * 4096);
    assert_eq!(sum[3] % 64, 0);
    println!("19 dominant blocks mod 65521, rows/zero rank/jet lower bound/non-null rank: {sum:?}");
}
