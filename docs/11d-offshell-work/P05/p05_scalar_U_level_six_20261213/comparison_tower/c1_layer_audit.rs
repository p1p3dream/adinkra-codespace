include!("c1_layer.rs");
fn mul(x: &Poly, y: &Poly) -> Poly {
    let mut a = vec![0; x.len() + y.len() - 1];
    for (i, &v) in x.iter().enumerate() {
        for (j, &z) in y.iter().enumerate() {
            a[i + j] = (a[i + j] + v * z) % P;
        }
    }
    a
}
fn check(l: &Cap, h: &Cap, rows: &M<W, Cap>) -> bool {
    let mut b = l
        .iter()
        .map(|(&u, &x)| (u, (x, h[&u])))
        .collect::<M<_, _>>();
    loop {
        let mut move_count = 0;
        for (&u, v) in rows.iter().rev() {
            let base = if [[0; 5], [2, 2, 0, 0, 0], [1; 5]].contains(&u) {
                1
            } else {
                0
            };
            let max = base
                + v.iter()
                    .map(|(k, &a)| {
                        let (x, y) = b[k];
                        (a * x).max(a * y)
                    })
                    .sum::<i64>();
            if max < 0 {
                return true;
            }
            for (k, &a) in v {
                let (x, y) = b[k];
                let other = max - (a * x).max(a * y);
                let mut r = x;
                let mut s = y;
                while r <= s && a * r + other < 0 {
                    r += 1;
                }
                while s >= r && a * s + other < 0 {
                    s -= 1;
                }
                if s < r {
                    return true;
                }
                if (r, s) != (x, y) {
                    move_count += 1;
                    b.insert(*k, (r, s));
                }
            }
        }
        if move_count == 0 {
            return false;
        }
    }
}
fn main() {
    let (lo, rows) = prices();
    assert_eq!(lo.values().sum::<i64>(), 38);
    let mut lower = lo.clone();
    for u in [[6, 0, 0, 0, 0], [5, 3, 1, 1, 1]] {
        assert_eq!(lower.insert(u, 1), Some(0));
    }
    let mut logs = M::new();
    let mut used = 0;
    for s in include_str!("c1_lines.log")
        .lines()
        .chain(include_str!("c1_partial.log").lines())
    {
        if !s.starts_with("minor ") && !s.starts_with("pencil ") {
            continue;
        }
        let a = nums(s);
        if ![6, 17, 19].contains(&a[0]) {
            continue;
        }
        let key = (a[0], w(&a[1..]));
        if s.starts_with("minor ") {
            let d = nums(s.split_once("poly ").unwrap().1);
            assert_eq!(d.last(), Some(&1));
            let old = logs.remove(&key).unwrap_or(vec![]);
            logs.insert(key, gcd(old, d));
            used += 1;
        } else if a[6] == 0 {
            logs.insert(key, vec![1]);
        } else if a[6] == a[7] {
            assert_eq!(logs[&key], a[8..a.len() - 1]);
        }
    }
    assert_eq!(logs.len(), 498);
    for (i, j) in [6, 17, 19].into_iter().enumerate() {
        let mut table = pure(j);
        for ((id, u), d) in &logs {
            if *id != j {
                continue;
            }
            let mut product = vec![1];
            let offset = table[&vec![1]][u];
            for (f, c) in &table {
                if f.len() > 1 {
                    for _ in 0..c[u] - offset {
                        product = mul(&product, f);
                    }
                }
            }
            assert_eq!(&product, d);
        }
        let mut dropped = [0; 3];
        let mut total = 0;
        for (f, h) in &mut table {
            if f == &[0, 1] {
                for s in include_str!("c1_jet.log").lines() {
                    let v = nums(s);
                    let x = h.get_mut(&w(&v)).unwrap();
                    *x = (*x).min(v[8 + i]);
                }
            }
            assert!(lower.iter().all(|(k, v)| h[k] >= *v));
            assert!(check(&lower, h, &rows));
            total += 1;
            for (a, u) in [[6, 0, 0, 0, 0], [5, 3, 1, 1, 1]].into_iter().enumerate() {
                let mut l = lower.clone();
                l.insert(u, 0);
                if !check(&l, h, &rows) {
                    dropped[a] += 1;
                }
            }
            if !check(&lo, h, &rows) {
                dropped[2] += 1;
            }
        }
        println!("{j}: {total} reversed order contradictions; no deduction after removing 60000, 53111, both: {dropped:?}");
    }
    println!("{used} selected minor polynomials; 498 gcds with complete factor products");
}
