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
fn num_polys() -> M<(i64, W), Vec<i64>> {
    let mut ret = M::new();
    let mut count = 0;
    let mut d = vec![];
    let mut cur = None;
    for s in read("l5_pencils.log").lines() {
        if s == "total 35" {
            continue;
        }
        let a = nums(s);
        let key = (a[0], w(&a[1..]));
        if let Some(c) = cur {
            assert_eq!(key, c);
        }
        if s.starts_with("minor ") {
            cur = Some(key);
            count += 1;
            let p = nums(s.split_once("poly ").unwrap().1);
            d = gcd(d, p);
        } else {
            assert!(s.starts_with("pencil "));
            assert_eq!(d, a[8..a.len() - 1]);
            assert_eq!(a[6] > a[7], d.is_empty());
            assert!(ret.insert(key, d).is_none());
            d = vec![];
            cur = None;
        }
    }
    assert!(cur.is_none());
    assert_eq!(ret.len(), 70);
    println!("{count} selected minors, 70 gcds");
    ret
}
fn main() {
    let mut lower = M::new();
    let mut zero = S::new();
    for s in read("j26.log")
        .lines()
        .filter(|s| s.starts_with("special ["))
    {
        let a = nums(s);
        assert_eq!(a[5] - a[6] - a[7], a[8]);
        assert_eq!(a[8], a[9]);
        assert!(lower.insert(w(&a), a[8]).is_none());
    }
    for s in read("j26plus.log")
        .lines()
        .filter(|s| s.starts_with("extra ["))
    {
        let a = nums(s);
        assert_eq!(lower[&w(&a)], a[6]);
        assert_eq!(a[7], 0);
        assert!(zero.insert(w(&a)));
    }
    assert_eq!((lower.len(), zero.len()), (14, 14));
    let pol = num_polys();
    let fac = [2064888125, 1];
    assert_eq!(26 * fac[0] % P, 75);
    let mut always = S::new();
    let mut cuts = 0;
    let mut fs = M::new();
    for (&(j, u), d) in &pol {
        if d.is_empty() {
            assert_eq!(j, 9);
            always.insert(u);
            continue;
        }
        if j == 9 && u != [0; 5] {
            let m = lower.get(&u).copied().unwrap_or(0);
            let mut prod = vec![1];
            for _ in 0..m {
                prod = mul(&prod, &fac);
            }
            assert_eq!(prod, *d);
            cuts += m;
        }
        if d.len() > 1 {
            let mut x = vec![1];
            while x.len() < d.len() {
                x = mul(
                    &x,
                    &[
                        d[d.len() - 2] * if d.len() == 3 { (P + 1) / 2 } else { 1 } % P,
                        1,
                    ],
                );
            }
            assert_eq!(&x, d);
            fs.entry((
                j,
                x[d.len() - 2] * (if d.len() == 3 { (P + 1) / 2 } else { 1 }) % P,
            ))
            .or_insert_with(S::new)
            .insert(u);
        }
    }
    assert_eq!(always, S::from([[4, 4, 4, 0, 0], [6, 2, 2, 2, 0]]));
    assert_eq!(fs.len(), 4);
    for s in read("l5_groups.log")
        .lines()
        .filter(|s| s.starts_with("family "))
    {
        let a = nums(s);
        let mut support = fs.remove(&(a[0], a[1])).unwrap();
        if a[0] == 9 {
            support.extend(&always);
        }
        assert_eq!(a[2], 1);
        assert_eq!(support.len(), a[3] as usize);
        assert_eq!(support, a[4..].chunks(5).map(w).collect());
    }
    assert!(fs.is_empty());
    // The two all-slope upper slots: k=1 directly, k=2 needs one nonvanishing coordinate.
    let key = [6, 2, 2, 2, 0];
    let mut col = M::new();
    let mut active = false;
    let raw = read(&std::env::args().nth(1).unwrap());
    for s in raw.lines() {
        if s.starts_with("begin ") {
            active = w(&nums(s)) == key;
            continue;
        }
        if active && (s.starts_with("r 9 ") || s.starts_with("r 10 ")) {
            let a = s
                .split_whitespace()
                .skip(1)
                .map(|x| x.parse::<i64>().unwrap())
                .collect::<Vec<_>>();
            for q in a[3..].chunks(2) {
                let v = col.entry((a[1], a[2], q[0])).or_insert([0; 2]);
                v[(a[0] - 9) as usize] = q[1];
            }
        }
    }
    let (i, [u, v]) = col
        .into_iter()
        .find(|(_, [u, v])| (26 * u - 75 * v) % P != 0)
        .unwrap();
    let mut widths = M::new();
    for s in read("l5_select.txt").lines() {
        let a = nums(s);
        widths.insert(w(&a), a[5]);
    }
    assert_eq!(widths[&key], 2);
    assert_eq!(widths[&[4, 4, 4, 0, 0]], 1);
    println!(
        "62220 modular coordinate {i:?} = 26*{u} - 75*{v} = {}. 44400 cap 1.",
        (26 * u - 75 * v).rem_euclid(P)
    );
    println!("{cuts} factors accounted for on 12 nonsinglet slots, plus two exceptions. 14 J lower counts attained at literal 26:-75. Four support groups reconciled.");
}
