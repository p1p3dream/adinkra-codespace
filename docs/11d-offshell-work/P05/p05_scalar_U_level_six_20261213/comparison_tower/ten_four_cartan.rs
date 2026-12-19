use std::collections::BTreeSet;
fn main() {
    let l = include_str!("ten_four_low.log")
        .lines()
        .next()
        .unwrap()
        .split_once("first [")
        .unwrap()
        .1;
    let mut seen = BTreeSet::new();
    let mut total = 0i128;
    let mut n = 0;
    for r in l.split("([").skip(1) {
        let (w, v) = r.split_once("], ").unwrap();
        let y: Vec<i128> = w.split(", ").map(|s| s.parse().unwrap()).collect();
        let c: i128 = v.split_once(')').unwrap().0.parse().unwrap();
        assert!(seen.insert(y.clone()));
        n += c;
        let mut a = 384;
        for j in 0..4 {
            a /= 1 + y[..j].iter().filter(|&&u| u == y[j]).count() as i128;
        }
        println!("{y:?} {a} x {c}");
        total += a * c;
    }
    assert_eq!(n, 149);
    let mut p = 1i128;
    let mut q = 1i128;
    for i in [1, 3, 5, 7] {
        p *= i + 5;
        q *= i;
        for j in [1, 3, 5, 7] {
            if i > j {
                p *= i + j + 10;
                q *= i + j;
            }
        }
    }
    assert_eq!(p % q, 0);
    println!("upper {total} cartan {} excess {}", p / q, total - p / q);
}
