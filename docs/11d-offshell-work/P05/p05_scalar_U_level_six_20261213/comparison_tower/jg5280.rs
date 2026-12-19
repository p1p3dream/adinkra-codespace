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
fn read(a: &[i64], rows: &[Block]) {
    let k = a[7] as usize;
    let n = (a[5] - a[6]) as usize;
    let mut cost = 0;
    let mut h = M::new();
    let mut base = rows[0].values().collect::<Vec<_>>();
    base.sort_by_key(|r| r.len());
    for r in base {
        push(&mut h, r.clone(), &mut cost);
        if h.len() == k {
            break;
        }
    }
    assert!(h.len() <= k);
    if k == h.len() {
        return;
    }
    let mut ans = vec![];
    for i in [5, 8, 10, 7, 9] {
        let mut m = h.clone();
        if i == 7 || i == 9 {
            for (&j, v) in &h {
                m.insert(j + n, v.iter().map(|(&t, &x)| (t + n, x)).collect());
            }
            let mut mat = rows[i + 1].clone();
            for (&c, v) in &rows[i] {
                mat.entry(c)
                    .or_default()
                    .extend(v.iter().map(|(&j, &x)| (j + n, x)));
            }
            let mut rr = mat.into_values().collect::<Vec<_>>();
            rr.sort_by_key(|r| r.len());
            for r in rr {
                push(&mut m, r, &mut cost);
                if m.len() == 2 * k {
                    break;
                }
            }
            ans.push(k - m.range(n..).count());
        } else {
            for v in rows[i].values() {
                push(&mut m, v.clone(), &mut cost);
                if m.len() == k {
                    break;
                }
            }
            ans.push(k - m.len());
        }
    }
    println!("extra {:?} {} {ans:?} {cost}", &a[..5], k - h.len());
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
