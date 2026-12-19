fn nums(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter_map(|q| q.parse().ok())
        .collect()
}
fn main() {
    let mut n = 0;
    let mut left = vec![];
    for l in include_str!("../window_audit.log")
        .lines()
        .filter(|s| s.starts_with("unchecked "))
    {
        let z = nums(l);
        if z[4] != 3 {
            left.push(z[0]);
            continue;
        }
        assert_eq!(&z[3..], &[0, 3, 0, 2, 0, 0, 0, 1, 0, 0]);
        assert!((1..=4).contains(&z[2]));
        let cap = 36 + 9 + z[2];
        assert!(128 - 44 > cap && 144 > cap && 160 - 109 > cap && 16 > 9 + z[2]);
        n += 1;
    }
    assert_eq!(n, 9);
    left.sort();
    assert_eq!(left, [761, 762, 763, 763]);
    for f in [include_str!("flip.log"), include_str!("flip_check.log")] {
        let v = nums(
            f.lines()
                .find(|l| l.starts_with("q1 "))
                .unwrap()
                .split("flip Gram")
                .nth(1)
                .unwrap(),
        );
        let t = |i: usize, j: usize| v[4 * i + j];
        let d = (0..3)
            .map(|j| {
                let c = [0, 1, 3];
                t(0, c[j])
                    * (t(1, c[(j + 1) % 3]) * t(2, c[(j + 2) % 3])
                        - t(2, c[(j + 1) % 3]) * t(1, c[(j + 2) % 3]))
            })
            .sum::<i64>();
        assert_ne!(d, 0);
        println!("0123 / 124 mixed T1 minor {d}");
    }
    assert!(include_str!("row9.log").contains("mask 15 output 2 unknowns 4 det 194217246720"));
    for s in [
        "dim <= 44",
        "2304/2304",
        "2424/2560",
        "total <= 109",
        "on 36 injective",
    ] {
        assert_eq!(include_str!("vector_spare.log").matches(s).count(), 2);
    }
    println!(
        "{n} spare vector inventories excluded, next {left:?}, necessary total {}",
        65536 * left[0]
    );
}
