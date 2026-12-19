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
fn read(a: &[i64], rows: &[Block]) {
    let k = a[7] as usize;
    let width = (a[5] - a[6]) as usize;
    let mut cost = 0;
    for id in [7, 9] {
        let mut horiz = M::new();
        let mut mat = M::<_, R>::new();
        for s in 0..2 {
            for (&key, r) in &rows[id + s] {
                let v = mat.entry(key).or_default();
                for (&j, &val) in r {
                    v.insert(j + width * s, val);
                }
            }
        }
        let mut all = mat.into_values().collect::<Vec<_>>();
        all.sort_by_key(|v| v.len());
        for v in all {
            push(&mut horiz, v, &mut cost)
        }
        assert!(horiz.len() <= 2 * k);
        let bank = horiz.into_values().collect::<Vec<_>>();
        let mut g = vec![];
        let mut max = 0;
        for t in 0..=k + 1 {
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
}
fn main() {
    let mut a = vec![];
    let mut rows = vec![M::new(); 11];
    let mut total = 0;
    for x in std::env::args().skip(1) {
        let mut n = 0;
        let mut closed = false;
        for line in std::fs::read_to_string(x).unwrap().lines() {
            let mut it = line.split_whitespace();
            let t = it.next().unwrap_or("");
            if !["begin", "end", "r", "inputs"].contains(&t) {
                continue;
            }
            if t == "inputs" {
                assert!(a.is_empty());
                closed = true;
                continue;
            }
            let b = it.map(|s| s.parse::<i64>().unwrap()).collect::<Vec<_>>();
            match t {
                "begin" => {
                    assert!(a.is_empty() && b.len() == 9 && b[8] < 15000000);
                    a = b;
                }
                "end" => {
                    assert_eq!(b[0], n);
                    read(&a, &rows);
                    total += 1;
                    a.clear();
                    n = 0;
                    for r in &mut rows {
                        r.clear()
                    }
                }
                "r" => {
                    let mut v = R::new();
                    assert!(b.len() % 2 == 1);
                    for c in b[3..].chunks_exact(2) {
                        assert!(0 <= c[0] && c[0] < a[5] - a[6] && c[1] != 0 && c[1].abs() < P);
                        assert!(v.insert(c[0] as usize, c[1]).is_none());
                    }
                    assert!(rows[b[0] as usize]
                        .insert((b[1] as usize, b[2] as usize), v)
                        .is_none());
                    n += 1;
                }
                _ => unreachable!(),
            }
        }
        assert!(closed);
    }
    println!("total {total}");
}
