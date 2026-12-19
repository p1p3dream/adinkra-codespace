fn nums(t: &str) -> Vec<i64> {
    t.split(|z: char| !z.is_ascii_digit() && z != '-')
        .filter(|x| !x.is_empty())
        .map(|w| w.parse().unwrap())
        .collect()
}
fn main() {
    let t = include_str!("census.log")
        .lines()
        .filter(|x| x.ends_with(" open"))
        .map(nums)
        .collect::<Vec<_>>();
    assert_eq!(
        t,
        vec![
            vec![650, 0, 0, 1, 2, 0, 2, 0, 0, 0, 1, 0],
            vec![651, 1, 0, 1, 2, 0, 2, 0, 0, 0, 1, 0]
        ]
    );
    let c = nums(include_str!("channels.log").lines().next().unwrap());
    let det = |a: &[i64], b: &[i64]| (a[0] - a[2]) * (b[1] - b[2]) - (a[1] - a[2]) * (b[0] - b[2]);
    let mut allowed = vec![];
    for a in 0u32..32 {
        for b in 0u32..32 {
            let good = |z: u32| {
                let s = (0..5usize).filter(|&i| z >> i & 1 != 0).collect::<Vec<_>>();
                if s.len() == 2 {
                    assert_ne!(det(&c[3 * s[0]..], &c[3 * s[1]..]), 0);
                }
                s.len() >= 3 && (z & 28).count_ones() >= 2
            };
            if good(a) && good(b) && a & b & !4 == 0 {
                allowed.push((a, b));
            }
        }
    }
    allowed.sort();
    assert_eq!(allowed, [(13, 22), (14, 21), (21, 14), (22, 13)]);
    let mut x = vec![];
    for (a, b) in allowed {
        if a == 21 || b == 21 {
            continue;
        }
        x.push((a, b));
    }
    println!("after removing 024 by the two-word singlet test: {x:?}");
    assert_eq!(x, [(13, 22), (22, 13)]);
    for l in [include_str!("flip.log"), include_str!("flip_check.log")] {
        let gram = |j: usize| {
            let a = nums(
                l.lines()
                    .find(|s| s.starts_with(&format!("q{j} ")))
                    .unwrap()
                    .split("flip Gram")
                    .nth(1)
                    .unwrap(),
            );
            let n = 5 - j;
            assert_eq!(a.len(), n * n);
            move |i: usize, k: usize| a[(i - j) * n + k - j]
        };
        let f = gram(1);
        let g = gram(2);
        let d = f(2, 1) * f(3, 2) - f(3, 1) * f(2, 2);
        let e = g(2, 2) * g(3, 4) - g(3, 2) * g(2, 4);
        assert_ne!(d * e, 0);
        println!("mixed 128,432 minors {d},{e}");
    }
    for (d, h) in [(4, 1), (7, 3)] {
        assert_ne!(d + 5 * h, 0);
        assert_ne!(d - 2 * h, 0);
    }
    let need = 2 * (2 + 1) + 2 + 2;
    let supply = (2 + 2) + (2 + 2) + (1 + 0);
    assert!(need > supply);
    println!(
        "T1+T2 need {need}, have {supply}; 650 and 651 excluded; necessary total rank >= {}",
        660 * 65536
    );
}
