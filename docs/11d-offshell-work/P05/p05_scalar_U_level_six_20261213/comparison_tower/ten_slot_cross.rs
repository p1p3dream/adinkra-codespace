// Independent exterior shuffle: the two appended basis vectors are inserted
// in reverse order; sign tracks the adjacent transpositions to the sorted word.
use std::collections::HashMap;
fn read(s: &str, k: i64) -> HashMap<i64, i128> {
    let mut r = HashMap::new();
    for l in s.lines() {
        let v: Vec<i64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
        if v[0] == k {
            assert_eq!(v[1].count_ones() as i64, k);
            assert!(r.insert(v[1], v[2] as i128).is_none());
        }
    }
    r
}
fn main() {
    let hi = read(include_str!("ten_slot13.tsv"), 13);
    let low = read(include_str!("ten_slot.tsv"), 11);
    assert_eq!((hi.len(), low.len()), (145065, 7116));
    for (i, j, n, d) in [(28, 31, 5138, -3141600i128), (29, 30, 7116, -17278800)] {
        let mut v = vec![];
        for (&w, &c) in &low {
            let mut masks: Vec<i32> = (0..32).filter(|i| w >> i & 1 == 1).collect();
            if masks.contains(&i) || masks.contains(&j) {
                continue;
            }
            masks.extend([j, i]);
            let mut s = -1;
            for t in 1..masks.len() {
                let mut q = t;
                while q > 0 && masks[q - 1] > masks[q] {
                    masks.swap(q - 1, q);
                    s = -s;
                    q -= 1;
                }
            }
            let u = masks.iter().fold(0i64, |z, k| z | (1i64 << k));
            if let Some(x) = hi.get(&u) {
                v.push(s * c * x);
            }
        }
        assert_eq!(v.len(), n);
        assert_eq!(v.iter().sum::<i128>(), d);
        assert!(v.iter().all(|x| d - x != d && d - 2 * x != d));
        println!("{i} {j} dot {d}; {n} single sign changes and {n} single omissions detected");
    }
}
