use std::collections::BTreeMap as M;
type R = M<usize, i64>;
const P: i64 = 2147483647;
fn inc(r: &mut R, i: usize, f: i64) {
    let a = r.entry(i).or_default();
    *a = (*a + f) % P;
    if *a == 0 {
        r.remove(&i);
    }
}
fn power(mut x: i64, mut y: i64) -> i64 {
    let mut z = 1;
    while y > 0 {
        if y % 2 == 1 {
            z = z * x % P
        }
        x = x * x % P;
        y /= 2;
    }
    z
}
fn push(h: &mut M<usize, R>, mut r: R, cost: &mut usize) {
    while let Some((&j, &a)) = r.first_key_value() {
        if let Some(t) = h.get(&j) {
            *cost += t.len();
            assert!(*cost < 15000000);
            for (&i, &v) in t {
                inc(&mut r, i, -a * v);
            }
        } else {
            let z = power(a, P - 2);
            for x in r.values_mut() {
                *x = *x * z % P;
            }
            h.insert(j, r);
            break;
        }
    }
}
type Block = M<(usize, usize), R>;
fn det(mut b: Vec<Vec<i64>>) -> i64 {
    let n = b.len();
    let mut d = 1;
    for i in 0..n {
        let Some(k) = (i..n).find(|&k| b[k][i] != 0) else {
            return 0;
        };
        if k != i {
            b.swap(k, i);
            d = -d
        }
        let f = power(b[i][i], P - 2);
        d = d * b[i][i] % P;
        for l in i + 1..n {
            let c = b[l][i] * f % P;
            for j in i..n {
                b[l][j] = (b[l][j] - c * b[i][j]) % P;
            }
        }
    }
    d.rem_euclid(P)
}
fn clean(mut a: Vec<i64>) -> Vec<i64> {
    while a.last() == Some(&0) {
        a.pop();
    }
    if let Some(&y) = a.last() {
        let v = power(y, P - 2);
        for x in &mut a {
            *x = (*x * v).rem_euclid(P)
        }
    }
    a
}
fn gcd(mut a: Vec<i64>, mut b: Vec<i64>) -> Vec<i64> {
    while !b.is_empty() {
        while !a.is_empty() && a.len() >= b.len() {
            let n = a.len() - b.len();
            let v = *a.last().unwrap();
            for (i, &x) in b.iter().enumerate() {
                a[n + i] = (a[n + i] - v * x) % P;
            }
            a = clean(a);
        }
        std::mem::swap(&mut a, &mut b)
    }
    a
}
fn nums(l: &str) -> Vec<i64> {
    l.split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|s| !s.is_empty())
        .map(|s| s.parse().unwrap())
        .collect()
}
type W = [i64; 5];
fn each(mut f: impl FnMut(W, usize, usize, &[Vec<R>])) {
    let mut sel = M::new();
    for line in include_str!("c1_select.txt").lines() {
        let v = nums(line);
        let w: W = v[..5].try_into().unwrap();
        assert!(sel.insert(w, (v[7], v[5])).is_none());
    }
    for file in std::env::args().skip(1) {
        let mut open = None;
        let mut rows = vec![vec![]; 10];
        let mut count = 0;
        let mut end = false;
        for s in std::fs::read_to_string(file).unwrap().lines() {
            if !matches!(
                s.split_whitespace().next(),
                Some("row" | "begin" | "block" | "end" | "inputs")
            ) {
                continue;
            }
            let a = nums(s);
            match s.split_whitespace().next().unwrap() {
                "begin" => {
                    let w: W = a[..5].try_into().unwrap();
                    assert_eq!(sel.remove(&w), Some((a[5], a[6])));
                    assert!(open.replace((w, a[5] as usize, a[6] as usize)).is_none());
                    assert!(a[7] < 15000000);
                    count += a[5];
                }
                "row" => {
                    let i = a[0] as usize;
                    let n = open.unwrap().1;
                    let mut r = R::new();
                    for c in a[3..].chunks(2) {
                        let j = c[0] as usize;
                        assert!(j < if i == 0 || i >= 8 { 2 * n } else { n });
                        assert!(c[1] != 0 && c[1].abs() < P && r.insert(j, c[1]).is_none());
                    }
                    rows[i].push(r);
                }
                "block" => {
                    assert_eq!(rows[a[0] as usize].len(), a[3] as usize);
                    assert!(a[4] < 15000000);
                }
                "end" => {
                    let (w, n, m) = open.take().unwrap();
                    assert_eq!(a, rows.iter().map(|r| r.len() as i64).collect::<Vec<_>>());
                    f(w, n, m, &rows);
                    for r in &mut rows {
                        r.clear();
                    }
                }
                "inputs" => {
                    assert_eq!(count, a[1]);
                    end = true;
                }
                _ => unreachable!(),
            }
        }
        assert!(end && open.is_none());
    }
    assert!(sel.is_empty());
}
fn echelon(rows: &[R], cost: &mut usize) -> M<usize, R> {
    let mut b = M::new();
    for r in rows {
        push(&mut b, r.clone(), cost);
    }
    b
}
fn project(r: &R, b: &M<usize, R>, n: usize, cost: &mut usize) -> R {
    let mut s = r.clone();
    for shift in [0, n] {
        for (&j, pr) in b {
            if let Some(&x) = s.get(&(j + shift)) {
                *cost += pr.len();
                assert!(*cost < 15000000);
                for (&i, &y) in pr {
                    inc(&mut s, i + shift, -x * y);
                }
            }
        }
    }
    s
}
fn single(rows: &[R], n: usize, t: Option<i64>) -> Vec<R> {
    rows.iter()
        .map(|a| {
            let mut v = R::new();
            for (&j, &x) in a {
                if j < n {
                    if t.is_some() {
                        inc(&mut v, j, x);
                    }
                } else {
                    inc(&mut v, j - n, x * t.unwrap_or(1));
                }
            }
            v
        })
        .collect()
}
fn bound(id: usize, a: W, width: usize, m: usize, low: &[R], pair: &[R]) {
    let mut cost = 0;
    let b = echelon(low, &mut cost);
    let k = m - b.len();
    let bank: Vec<_> = pair
        .iter()
        .map(|r| project(r, &b, width, &mut cost))
        .filter(|r| !r.is_empty())
        .collect();
    if k == 0 {
        println!("pencil {id} {a:?} k 0 max 0 common [1] cost {cost}");
        return;
    }
    let mut g = vec![];
    let mut max = 0;
    for t in 0..=usize::min(k + 1, 4) {
        let mut piv = M::new();
        let mut rr = vec![];
        for j in 0..bank.len() {
            let i = (t + j) % bank.len();
            let l = piv.len();
            let mut v = R::new();
            for (&h, &val) in &bank[i] {
                inc(
                    &mut v,
                    h % width,
                    val * if h >= width { t as i64 } else { 1 },
                );
            }
            push(&mut piv, v, &mut cost);
            if l < piv.len() {
                rr.push(i)
            }
            if piv.len() == k {
                break;
            }
        }
        max = max.max(rr.len());
        if rr.len() != k {
            continue;
        }
        let mut m = vec![1i64];
        let mut p = vec![0; k + 1];
        for i in 0..=k + 1 {
            let y = det(rr
                .iter()
                .map(|&u| {
                    piv.keys()
                        .map(|&j| {
                            (bank[u].get(&j).copied().unwrap_or(0)
                                + i as i64 * bank[u].get(&(j + width)).copied().unwrap_or(0))
                                % P
                        })
                        .collect()
                })
                .collect());
            let eval = |q: &[i64]| q.iter().rev().fold(0, |s, &x| (s * i as i64 + x) % P);
            if i == k + 1 {
                assert_eq!(eval(&p).rem_euclid(P), y);
                break;
            }
            let c = (y - eval(&p)) * power(eval(&m), P - 2) % P;
            for j in 0..=i {
                p[j] = (p[j] + c * m[j]) % P;
            }
            m.push(0);
            for j in (0..m.len()).rev() {
                m[j] = ((if j == 0 { 0 } else { m[j - 1] }) - i as i64 * m[j]) % P;
            }
        }
        let p = clean(p);
        assert!(!p.is_empty());
        let z = gcd(g.clone(), p.clone());
        if g != z {
            println!(
                "minor {id} {:?} t {t} rows {rr:?} cols {:?} poly {p:?}",
                &a[..5],
                piv.keys().collect::<Vec<_>>()
            );
        }
        g = z;
        if g.len() == 1 {
            break;
        }
    }
    println!(
        "pencil {id} {:?} k {k} max {max} common {g:?} cost {cost}",
        &a[..5]
    );
}
fn main() {
    let mut todo = M::new();
    for s in include_str!("c1_lines.log")
        .lines()
        .filter(|s| s.starts_with("pencil "))
    {
        let a = nums(s);
        if [6, 17, 19].contains(&a[0]) && a[6] > a[7] {
            let w: W = a[1..6].try_into().unwrap();
            todo.insert((w, a[0]), (a[6] - a[7]) as usize);
        }
    }
    let mut count = 0;
    each(|w, n, m, r| {
        for (id, idx) in [(6, 6), (17, 8), (19, 9)] {
            if let Some(d) = todo.remove(&(w, id)) {
                count += 1;
                let a = if id == 6 {
                    r[idx].clone()
                } else {
                    single(&r[idx], n, None)
                };
                bound(id as usize, w, n, m - d, &a, &r[0]);
            }
        }
    });
    assert!(todo.is_empty());
    println!("total {count}");
}
