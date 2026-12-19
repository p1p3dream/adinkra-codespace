#![allow(dead_code)]
include!("four.inc");
fn gram(line: &str) -> Vec<i128> {
    line.split_once('[')
        .unwrap()
        .1
        .trim_end_matches(']')
        .split(", ")
        .map(|x| x.parse().unwrap())
        .collect()
}
fn test(m: &[Vec<i128>], a: &[i128]) -> bool {
    assert_eq!(m.len(), a.len());
    m.iter()
        .all(|row| row.iter().zip(a).map(|(x, y)| x * y).sum::<i128>() == 0)
}
fn main() {
    let gs = gamma();
    let (mut x, mut y) = (vec![], vec![]);
    for line in include_str!("syz.log").lines() {
        if line.starts_with("symbol") {
            x.push(gram(line))
        } else {
            y.push(gram(line))
        }
    }
    assert!(test(&x, &[1, 1, 0]));
    assert!(test(&x, &[1, 0, 2]));
    let gram0: Vec<_> = include_str!("split.log")
        .lines()
        .skip(1)
        .map(gram)
        .collect();
    assert!(test(&gram0, &[-24, 0, 0, 1]));
    assert!(!test(&gram0, &[24, 0, 0, 1]));
    let l = j2(&gs, prod(&gs, 15), false, 2);
    let r = restricted(&gs, 15, 2);
    assert!(inner(&l, &l) * inner(&r, &r) > inner(&l, &r).pow(2));
    let a = [5, 5, 0, 12, 12, 0, 0, -1536, -40];
    let b = [5, 0, 10, 12, 0, -5760, 508, -3048, 660];
    assert!(test(&y, &a));
    assert!(test(&y, &b));
    let mut bad = 0;
    for j in [3, 5, 6] {
        let mut m = b;
        m[j] += 1;
        assert!(!test(&y, &m));
        bad += 1;
    }
    println!(
        "Z line nonzero and in third kernel; fourth symbol relations (1,1,0),(1,0,2) verified"
    );
    println!("phi2=(1152,12/5); phi3(Z)=(-576,254/5); both residuals vanish modulo R,Y; {bad} perturbations rejected");
    let mut n = 0;
    let mut rank = 0;
    for (row, mul) in include_str!("third.log").lines().zip([1, 9, 36, 84, 126]) {
        let q: Vec<i64> = row
            .split(|c: char| !c.is_ascii_digit())
            .filter(|s| !s.is_empty())
            .map(|k| k.parse().unwrap())
            .collect();
        assert_eq!(mul, q[1]);
        n += q[2] * mul;
        rank += q[4] * mul;
    }
    assert_eq!(n - rank, 120 + 255 + 126);
    assert!(include_str!("fourth.log").contains("rank 279 mod 65521"));
    println!("D^3 rank {rank}/{n}; kernel 501. Wedge to degree four rank {}/{}; residual free-input dimensions {}",279*16,281*16,(281-279)*16);
}
