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
fn main() {
    let gd = ranks("g42.log", "[");
    let cd = ranks("plane4224.log", "[");
    let ints = ranks("gd_kernel.log", "exact [");
    let tail = ranks("last63.log", "exact [");
    assert_eq!((gd.len(), cd.len(), ints.len()), (166, 166, 78));
    let mut diff = S::new();
    let mut caps = M::new();
    for l in read("cd_select.txt").lines() {
        let a = nums(l);
        let u = w(&a);
        let (n, r) = gd[&u];
        assert_eq!(cd[&u], (a[7], a[8]));
        assert_eq!(n, a[7]);
        assert!(r >= a[8]);
        if r != a[8] {
            diff.insert(u);
        }
        assert_eq!(ints.get(&u).or_else(|| tail.get(&u)), Some(&(n, r)));
        assert!(caps.insert(u, a[5]).is_none());
    }
    assert_eq!(caps.len(), 79);
    assert_eq!(diff.len(), 7);
    for (u, v) in &gd {
        if !caps.contains_key(u) {
            assert_eq!(v, &cd[u]);
        }
    }
    println!("Unequal bounds only at {diff:?}");
    let mut seen = S::new();
    for l in read("cd_bank.log")
        .lines()
        .filter(|s| s.starts_with("begin "))
    {
        let a = nums(l);
        let u = w(&a);
        assert_eq!(cd[&u], (a[5], a[6]));
        assert_eq!(caps[&u], a[7]);
        assert!(seen.insert(u));
    }
    assert_eq!(seen.len(), 79);
    let mut factors = M::new();
    let mut special = S::new();
    let lines = read("cd_groups.log");
    let mut it = lines.lines().filter(|s| !s.starts_with("obstruction to separation:"));
    while let Some(l) = it.next() {
        let a = nums(l);
        let f = nums(
            l.split("factor ")
                .nth(1)
                .unwrap()
                .split(']')
                .next()
                .unwrap(),
        );
        let i = 1 + f.len();
        let pos: S<_> = a[i + 1..].chunks(5).map(w).collect();
        assert_eq!(pos.len(), a[i] as usize);
        let p = it.next().unwrap();
        if f == [P - 63, 1] {
            assert_eq!(a[0], 7);
            special = pos.clone();
            assert!(p.starts_with("pass false"));
        } else {
            assert!(p.starts_with("pass true"));
            let costs = p
                .split("sum [")
                .nth(1)
                .unwrap()
                .trim_end_matches(']')
                .split(", ")
                .map(|s| s.parse::<i64>().unwrap())
                .collect::<Vec<_>>();
            assert_eq!(costs.len(), pos.len());
            assert!(costs.iter().all(|&i| i < 0));
        }
        assert!(factors.insert((a[0], f), pos).is_none());
    }
    assert_eq!(factors.len(), 16);
    let mut d = vec![];
    let mut seen = S::new();
    let mut count = 0;
    for l in read("cd_pencils.log").lines() {
        if l == "total 79" { continue; }        let a = nums(l);
        let j = a[0];
        let u = w(&a[1..]);
        assert!([7, 9].contains(&j));
        if l.starts_with("minor ") {
            count += 1;
            let p = nums(l.split("poly ").nth(1).unwrap());
            assert!(p.len() <= caps[&u] as usize + 1);
            d = gcd(d, p);
        } else {
            assert!(l.starts_with("pencil "));
            assert_eq!(a[6], caps[&u]);
            assert_eq!(a[7], a[6]);
            assert_eq!(d, a[8..a.len() - 1]);
            assert!(seen.insert((j, u)));
            let mut prod = vec![1];
            for ((id, f), positions) in &factors {
                if *id != j {
                    continue;
                }
                let g = gcd(d.clone(), f.clone());
                if positions.contains(&u) {
                    assert_eq!(&g, f);
                    prod = mul(&prod, f);
                } else {
                    assert_eq!(g, [1]);
                }
            }
            let deriv = (1..d.len()).map(|i| d[i] * i as i64 % P).collect();
            assert_eq!(mul(&prod, &gcd(d.clone(), deriv)), d);
            d.clear();
        }
    }
    assert_eq!(seen.len(), 158);
    assert!(d.is_empty());
    let prev = nums(read("final_low.log").lines().next().unwrap())
        .chunks(6)
        .map(w)
        .collect::<S<_>>();
    assert_eq!(prev, special);
    assert_eq!(special.len(), 31);
    let mut pivots = S::new();
    for i in 2..=6 {
        for l in read(&format!("sixty-{i}.log"))
            .lines()
            .filter(|l| l.starts_with("checked "))
        {
            assert!(l.contains("ratio 1:63"));
            assert!(pivots.insert(w(&nums(l))));
        }
    }
    assert_eq!(pivots.len(), 6);
    assert!(pivots.is_subset(&special));
    assert!(pivots.is_disjoint(&diff));
    let pos = S::from([[7, 3, 1, 1, 1], [8, 2, 2, 0, 0]]);
    assert!(pos.is_subset(&special));
    assert!(pos.is_disjoint(&diff));
    println!("{count} minors; 158 gcds; 16 disjoint support pieces. Same 31 at 63. Removed {pivots:?} off literal 63; positives {pos:?} at literal 63 all have equal bounds. Exceptions present in support: {:?}",diff.intersection(&special).collect::<Vec<_>>());
}
