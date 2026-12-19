use std::collections::{BTreeMap as M, BTreeSet as S};
type W = [i64; 5];
fn nums(s: &str) -> Vec<i64> {
    s.split(|c: char| !c.is_ascii_digit())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse().unwrap())
        .collect()
}
fn w(s: &[i64]) -> W {
    s[..5].try_into().unwrap()
}
fn read(f: &str) -> String {
    std::fs::read_to_string(f).unwrap()
}
fn ranks(f: &str, prefix: &str) -> M<W, (i64, i64)> {
    let mut m = M::new();
    for l in read(f).lines().filter(|l| l.starts_with(prefix)) {
        let a = nums(l);
        assert!(m.insert(w(&a), (a[5], a[6])).is_none());
    }
    m
}
const P: i64 = 2147483647;
fn mul(a: &[i64], b: &[i64]) -> Vec<i64> {
    let mut c = vec![0; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            c[i + j] = (c[i + j] + x * y) % P;
        }
    }
    c
}
fn rem(mut a: Vec<i64>, b: &[i64]) -> Vec<i64> {
    assert_eq!(b.last(), Some(&1));
    while a.len() >= b.len() {
        let k = a.len() - b.len();
        let t = *a.last().unwrap();
        for (j, x) in b.iter().enumerate() {
            a[k + j] = (a[k + j] - t * x).rem_euclid(P);
        }
        while a.last() == Some(&0) {
            a.pop();
        }
    }
    a
}
fn gcd(mut a: Vec<i64>, mut b: Vec<i64>) -> Vec<i64> {
    while !b.is_empty() {
        let mut x = *b.last().unwrap();
        assert!(x > 0);
        let mut y = 1;
        let mut n = P - 2;
        while n > 0 {
            if n % 2 == 1 {
                y = y * x % P;
            }
            x = x * x % P;
            n /= 2;
        }
        for t in &mut b {
            *t = *t * y % P;
        }
        let c = rem(a, &b);
        a = b;
        b = c;
    }
    a
}
fn check(line: &str, d: usize) -> bool {
    let mut piv = None;
    let mut n = 0;
    for row in line
        .strip_prefix("residual {")
        .unwrap()
        .trim_end_matches('}')
        .split("}, ")
    {
        let (p, x) = row.split_once(": {").unwrap();
        let p: usize = p.parse().unwrap();
        if p % 2 != 0 || piv.is_some_and(|i| i >= p) {
            return false;
        }
        piv = Some(p);
        n += 1;
        let mut z = M::new();
        for col in x.split(", ") {
            let (j, c) = col.split_once(": ").unwrap();
            let j: usize = j.parse().unwrap();
            let c: i128 = c.parse().unwrap();
            if j < p || z.insert(j, c).is_some() {
                return false;
            }
        }
        if z.get(&p).copied().unwrap_or(0) == 0 {
            return false;
        }
        for (&i, &x) in &z {
            let y = z.get(&(i ^ 1)).copied().unwrap_or(0);
            if i % 2 == 0 && 5 * x + 6 * y != 0 || i % 2 == 1 && 6 * x + 5 * y != 0 {
                return false;
            }
        }
    }
    n == d
}
fn main() {
    let plane = ranks("plane36960.log", "[");
    let l = ranks("special36960.log", "[");
    let mut seen = S::new();
    let mut res = 0;
    let mut short = 0;
    let holes = read("ab_select.txt")
        .lines()
        .map(|s| w(&nums(s)))
        .collect::<S<_>>();
    for i in 0..5 {
        let log = read(&if i == 4 {
            "slopes36960.log".into()
        } else {
            format!("ab-complement-{i}.log")
        });
        let mut lines = log.lines();
        let mut num = 0;
        while let Some(row) = lines.next() {
            if !row.starts_with("type [") {
                continue;
            }
            let a = nums(row);
            let u = w(&a);
            assert!(seen.insert(u));
            num += 1;
            assert_eq!(plane[&u].0, l[&u].0);
            assert_eq!(plane[&u].1, a[5]);
            assert_eq!(a[5] - a[6], a[8]);
            assert_eq!(a[6], l[&u].1);
            assert!(a[7] < 15000000);
            if a[8] > 0 {
                let text = lines.next().unwrap();
                assert!(check(text, a[8] as usize));
                assert!(!check(&text.replace(": -", ": "), a[8] as usize));
                res += 1;
                short += a[8];
            } else if i == 4 {
                assert!(!holes.contains(&u));
            }
        }
        assert_eq!(num, if i == 4 { 74 } else { 23 });
    }
    assert_eq!((seen.len(), plane.len(), l.len()), (166, 166, 166));
    let mut bc = S::new();
    for i in 0..2 {
        for s in read(&format!("cartanc-{i}.log"))
            .lines()
            .filter(|l| l.starts_with('['))
        {
            let a = nums(s);
            let u = w(&a);
            assert!(bc.insert(u));
            assert_eq!(plane[&u], (a[5], a[6] - a[10]));
        }
    }
    assert_eq!(bc, seen);
    println!("166 plane ranks exact: 92 full residual checks + 74 previous, no zero-gap omission on the 29 positive caps. {res} nonempty residuals, {short} independent pairs, all 6:-5, all sign mutations rejected. C+B reaches every plane rank.");
}
