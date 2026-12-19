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
    let ids = [1, 2, 3, 4, 5, 7];
    let mut limits = M::new();
    for l in read("c1_select.txt").lines() {
        let v = nums(l);
        assert!(limits.insert(w(&v), (v[7], v[5])).is_none());
    }
    let mut ranks = M::new();
    for id in 0..4 {
        let mut pos = None;
        for s in read(&format!("c1-{id}.log")).lines() {
            let a = nums(s);
            if s.starts_with("begin ") {
                let u = w(&a);
                assert_eq!(limits[&u], (a[5], a[6]));
                pos = Some(u);
            }
            if s.starts_with("end ") {
                let u = pos.take().unwrap();
                assert_eq!(a.len(), 10);
                for i in ids {
                    assert!(ranks.insert((i, u), limits[&u].1 - a[i as usize]).is_none());
                }
            }
        }
    }
    let mut pol = M::new();
    let mut inf = S::new();
    let mut d = vec![];
    let mut minors = 0;
    for s in read("c1_lines.log").lines() {
        let a = nums(s);
        let i = a[0];
        if !ids.contains(&i) {
            continue;
        }
        let key = (i, w(&a[1..]));
        if s.starts_with("minor ") {
            minors += 1;
            let p = nums(s.split_once("poly ").unwrap().1);
            d = gcd(d, p);
            continue;
        }
        assert_eq!(ranks[&key], a[6]);
        if s.starts_with("infty ") {
            if a[7] > 0 {
                inf.insert(key);
            }
            continue;
        }
        assert!(s.starts_with("pencil ") && a[7] <= a[6] && *a.last().unwrap() < 15000000);
        if a[6] == 0 {
            d = vec![1];
        }
        assert_eq!(d, a[8..a.len() - 1]);
        assert_eq!(d.is_empty(), a[6] > a[7]);
        assert!(pol.insert(key, d).is_none());
        d = vec![];
    }
    assert_eq!(pol.len(), 166 * 6);
    let mut certs = S::new();
    let mut groups = M::<i64, Vec<Vec<i64>>>::new();
    let mut scope = None;
    let mut passes = 0;
    for s in read("c1_groups.log").lines() {
        if s.starts_with("family ") {
            let a = nums(s);
            let id = a[0];
            if !ids.contains(&id) {
                continue;
            }
            let p = nums(
                s.split_once("factor ")
                    .unwrap()
                    .1
                    .split(']')
                    .next()
                    .unwrap(),
            );
            let start = p.len() + 2;
            let v = a[start..].chunks(5).map(w).collect::<S<_>>();
            assert_eq!(v.len() as i64, a[start - 1]);
            let mut expected = S::new();
            for (&(j, u), q) in &pol {
                if j != id {
                    continue;
                }
                if if p.is_empty() {
                    inf.contains(&(j, u))
                } else {
                    q.is_empty() || p.len() > 1 && rem(q.clone(), &p).is_empty()
                } {
                    expected.insert(u);
                }
            }
            assert_eq!(v, expected);
            groups.entry(id).or_default().push(p.clone());
            scope = Some((id, p, v));
        } else if s.starts_with("pass ") {
            if let Some((i, p, v)) = scope.take() {
                if s.starts_with("pass true") {
                    if s.contains("reused") {
                        assert!(certs.contains(&v));
                    } else {
                        if !v.is_empty() {
                            let cost = s
                                .split_once("sum [")
                                .unwrap()
                                .1
                                .trim_end_matches(']')
                                .split(", ")
                                .map(|s| s.parse::<i64>().unwrap())
                                .collect::<Vec<_>>();
                            assert_eq!(cost.len(), v.len());
                            assert!(cost.iter().all(|&x| x < 0));
                        }
                        certs.insert(v);
                    }
                    passes += 1;
                } else {
                    assert!([3, 5].contains(&i) && p == [0, 1]);
                    let prior = read("g_check.log");
                    let s = prior
                        .lines()
                        .find(|s| {
                            s.starts_with(&format!(
                                "scope 0 type {} upper",
                                if i == 3 { 45056 } else { 160160 }
                            ))
                        })
                        .unwrap();
                    let a = nums(s.split_once("upper ").unwrap().1);
                    let f = a.chunks(6).map(|c| (w(c), c[5])).collect::<M<_, _>>();
                    assert_eq!(v, f.keys().copied().collect());
                    for (&u, &x) in &f {
                        assert_eq!(ranks[&(i, u)], x);
                    }
                    println!(
                        "id {i}: all {} exceptional caps equal regular scalar counts",
                        f.len()
                    );
                }
            }
        }
    }
    for i in ids {
        let gs = &groups[&i];
        assert!(gs.contains(&vec![]) && gs.contains(&vec![1]));
        for (&(j, _), d) in &pol {
            if i != j || d.len() <= 1 {
                continue;
            }
            let der = (1..d.len()).map(|k| k as i64 * d[k] % P).collect();
            let mut prod = gcd(d.clone(), der);
            for p in gs.iter().filter(|x| x.len() > 1) {
                let g = gcd(d.clone(), p.clone());
                if g.len() > 1 {
                    assert_eq!(&g, p);
                    prod = mul(&prod, p);
                }
            }
            assert_eq!(&prod, d);
        }
    }
    println!(
        "{} minors on {} positions. {passes} empty or strict groups and two scalar transfers",
        minors,
        pol.len()
    );
}
