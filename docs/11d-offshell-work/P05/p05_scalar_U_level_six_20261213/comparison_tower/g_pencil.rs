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
    let mut cost = 0;
    let n = a[5] - a[6];
    for idx in [7, 9] {
        if idx == 7 && a[..5] == [0; 5] {
            continue;
        }
        let u = &rows[idx];
        let b = &rows[idx + 1];
        let mut mat = M::new();
        for (&i, v) in u.iter() {
            mat.insert(i, v.clone());
        }
        for (&i, v) in b.iter() {
            for (&j, &x) in v {
                mat.entry(i)
                    .or_insert_with(R::new)
                    .insert(j + (n as usize), x);
            }
        }
        let mut rr = mat.into_values().collect::<Vec<_>>();
        rr.sort_by_key(|r| r.len());
        let mut h = M::new();
        for r in rr {
            push(&mut h, r, &mut cost);
            if h.len() == 2 * k {
                break;
            }
        }
        let horizontal = h.len();
        assert!(horizontal <= k * 2);
        let sel = h
            .keys()
            .copied()
            .filter(|i| *i < (n as usize))
            .collect::<Vec<_>>();
        assert_eq!(sel.len(), k);
        let mut oper = vec![R::new(); k];
        let mut kill = M::new();
        for (&i, row) in &h {
            let mut r = R::new();
            for (j, &u) in sel.iter().enumerate() {
                if let Some(&v) = row.get(&(u + (n as usize))) {
                    r.insert(j, v);
                }
            }
            if i >= (n as usize) {
                push(&mut kill, r, &mut cost);
            }
        }
        assert_eq!(kill.len() + k, horizontal);
        if horizontal < 2 * k {
            for j in (0..k).rev() {
                let mut r = R::new();
                for (l, &z) in sel.iter().enumerate() {
                    if let Some(&a) = h[&sel[j]].get(&(z + (n as usize))) {
                        inc(&mut r, l, a);
                    }
                    if l > j {
                        if let Some(&x) = h[&sel[j]].get(&z) {
                            for (&i, &v) in &oper[l] {
                                inc(&mut r, i, -x * v);
                            }
                        }
                    }
                }
                oper[j] = r;
            }
            loop {
                let n = kill.len();
                for v in kill.clone().values() {
                    let mut t = R::new();
                    for (&i, &x) in v {
                        for (&j, &y) in &oper[i] {
                            inc(&mut t, j, x * y);
                        }
                    }
                    push(&mut kill, t, &mut cost);
                }
                if n == kill.len() || kill.len() == k {
                    break;
                }
            }
        }
        let piv = (0..k).filter(|i| !kill.contains_key(i)).collect::<Vec<_>>();
        let mut vals = vec![];
        for &j in &piv {
            let mut r = oper[j].clone();
            for (&i, row) in &kill {
                if let Some(&x) = r.get(&i) {
                    for (&l, &y) in row {
                        inc(&mut r, l, -x * y);
                    }
                }
            }
            vals.push(
                piv.iter()
                    .map(|i| r.get(i).copied().unwrap_or(0).rem_euclid(P))
                    .collect::<Vec<_>>(),
            );
        }
        println!(
            "type {idx} {:?} k {k} horizontal {horizontal} left {} operator {vals:?} cost {cost}",
            &a[..5],
            piv.len()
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
