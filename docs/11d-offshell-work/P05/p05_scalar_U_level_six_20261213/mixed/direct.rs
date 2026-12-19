// Short proof cross-check. Import dimensions, widths and Fock locations
// directly from the D5 denominator certificate, not from inventory encodings.
fn list(s: &str) -> Vec<i32> {
    s.trim_matches(|c| c == '[' || c == ']')
        .split(", ")
        .filter_map(|x| x.parse().ok())
        .collect()
}
fn main() {
    let mut count = 0;
    let mut large = 0;
    let mut none = 0;
    let mut hit = 0;
    let mut special = 0;
    let mut size = 0;
    for line in include_str!("sieve.log").lines() {
        count += 1;
        let (a, b) = line
            .strip_prefix("weights ")
            .unwrap()
            .split_once(" layers ")
            .unwrap();
        let (l, b) = b.split_once(" size ").unwrap();
        let (v, b) = b.split_once(" active ").unwrap();
        let (t, _) = b.split_once(" max depth ").unwrap();
        let w = list(a);
        let layers = list(l);
        let z = v.parse::<i32>().unwrap();
        let power = if w[4] == 0 { z } else { 2 * z };
        let width = w[0];
        let j = layers[0];
        size += z * layers.len() as i32;
        if width > 4 || power > 3214 {
            large += 1;
            continue;
        }
        if j > width {
            assert_eq!((z, w, layers), (672, vec![3, 3, 3, 3, 3], vec![5, 11]));
            special += 1;
            continue;
        }
        if !list(t).is_empty() {
            hit += 1;
            assert!(width >= 2)
        } else {
            none += 1;
        }
        assert!(j <= width);
    }
    assert_eq!((size, count, special), (65536, 15, 1));
    println!("Dimension {size}, {count} packages: {large} past width/size bounds; {special} exception; {none} no active match; {hit} active-compatible.");
    for d in 4..=8 {
        let k = d / 2;
        let n: Vec<_> = (0..=k).map(|i| 2 * (k + 1 - i)).collect();
        let j: Vec<_> = (0..=k).filter(|&i| i + n[i] > d).collect();
        assert_eq!(j, if d % 2 == 0 { vec![0, 1] } else { vec![0] });
        println!("d={d}: full low envelope through {k}, functional harmonic indices {j:?}");
    }
}
