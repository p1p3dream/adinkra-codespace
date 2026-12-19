fn main() {
    for (label, n, top, c) in [
        ("chiral", 1, 1, &[1, 2, 1][..]),
        ("vector", 1, 2, &[1, 1, 0, 1, 1]),
        ("old minimal", 1, 4, &[1, 1, 0, 0, 0, 0, 0, 1, 1]),
        ("vector", 2, 2, &[1, 2, 2, 2, 1]),
        ("half hyper", 2, 1, &[1, 2, 1]),
        ("full hyper", 2, 1, &[2, 4, 2]),
        ("Yang Mills", 3, 2, &[1, 4, 6, 4, 1]),
        ("Yang Mills", 4, 2, &[1, 4, 6, 4, 1]),
        ("pure gravity", 4, 4, &[1, 4, 6, 4, 2, 4, 6, 4, 1]),
        ("gravity", 8, 4, &[1, 8, 28, 56, 70, 56, 28, 8, 1]),
    ] {
        let mut x = c.to_vec();
        let mut p = vec![1];
        for _ in 0..n {
            p.push(0);
            for j in (1..p.len()).rev() {
                p[j] += p[j - 1];
            }
        }
        let mut v = vec![];
        for i in 0..x.len() {
            let a = x[i];
            assert!(a >= 0);
            if a == 0 {
                continue;
            }
            for _ in 0..a {
                v.push(top - i as i32);
            }
            for j in 0..p.len() {
                x[i + j] -= a * p[j];
            }
        }
        assert_eq!(v.len() * (1 << n), c.iter().sum::<i32>() as usize);
        println!(
            "N={n} {label}: twice top helicities {v:?} multiplicity {}, parity {}",
            v.len(),
            if v.len() % 2 == 0 { "even" } else { "odd" }
        );
    }
}
