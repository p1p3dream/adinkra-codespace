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
    let ids = [18, 26, 14, 8];
    let mut exact = M::new();
    let mut need = M::new();
    let mut picks = M::new();
    for i in 0..4 {
        for l in read(&format!("t-h{i}.log"))
            .lines()
            .filter(|x| x.starts_with("slot "))
        {
            let a = nums(l);
            assert!(exact.insert(w(&a), a[6..9].to_vec()).is_none());
        }
    }
    for l in read("h_pre.log")
        .lines()
        .filter(|l| l.starts_with("probe 9 "))
    {
        let a = nums(l);
        let u = w(&a[1..]);
        let (m, r, v, p) = (a[6], a[7], a[9], a[11]);
        assert_eq!(r, a[8]);
        assert!(v <= a[10] && p <= r && r <= m);
        if r > p || v < a[10] {
            assert_eq!(exact.remove(&u), Some(vec![v, r, p]));
        }
        if r > p {
            need.insert(u, r - p);
        }
        assert!(picks.insert(u, m - r).is_none());
    }
    assert_eq!(picks.len(), 166);
    assert_eq!(need.len(), 21);
    assert!(exact.is_empty());
    let mut alt = S::new();
    for l in read("t_tail.log").lines() {
        let a = nums(l);
        let u = w(&a);
        assert_eq!(need.remove(&u), Some(a[5]));
        let id = match &a[6..a.len() - 1] {
            [1] => continue,
            [75, 26] | [5625, 3900, 676] => 26,
            [15, 14] => 14,
            [15, 8] => {
                assert!(l.contains("[-15, 8]"));
                8
            }
            _ => panic!(),
        };
        alt.insert((id, u));
    }
    assert!(need.is_empty());
    let mut sel = M::new();
    let mut d = vec![];
    let mut minors = 0;
    let mut infty = M::new();
    for file in ["c1_lines.log", "t_ex.log"] {
        for s in read(file).lines() {
            let a = nums(s);
            let id = a[0];
            if file == "c1_lines.log" && id != 18 {
                continue;
            }
            let u = w(&a[1..]);
            let k = (id, u);
            if id == 18 && !s.starts_with("minor ") {
                assert_eq!(a[6], picks[&u]);
            } else {
                assert!(id==18 || alt.contains(&k));
            }
            if s.starts_with("minor ") {
                d = gcd(d, nums(s.split_once("poly ").unwrap().1));
                minors += 1;
            } else if s.starts_with("infty ") {
                assert!(infty.insert(k, a[7] > 0).is_none());
            } else {
                assert!(s.starts_with("pencil ") && a[7] <= a[6] && *a.last().unwrap() < 15000000);
                if a[6] == 0 {
                    d = vec![1];
                }
                assert_eq!(d, a[8..a.len() - 1]);
                assert_eq!(d.is_empty(), a[6] > a[7]);
                assert!(sel.insert(k, d).is_none());
                d = vec![];
            }
        }
    }
    let mut pol = M::new();
    let mut inf = S::new();
    for &i in &ids {
        for &u in picks.keys() {
            let k = if alt.contains(&(i, u)) {
                (i, u)
            } else {
                (18, u)
            };
            if infty[&k] {
                inf.insert((i, u));
            }
            pol.insert((i, u), sel[&k].clone());
        }
    }
    let mut certs = S::new();
    let mut groups = M::<i64, Vec<Vec<i64>>>::new();
    let mut scope = None;
    let mut passes = 0;
    for s in read("t_anchor.log")
        .lines()
        .chain(read("t_groups.log").lines())
    {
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
                    panic!("missing certificate {i} {p:?}");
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
        "{} minors on {} positions. {passes} empty or strict groups; 21 exact tails",
        minors,
        pol.len()
    );
}
