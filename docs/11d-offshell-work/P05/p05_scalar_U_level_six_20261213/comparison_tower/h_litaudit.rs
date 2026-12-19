include!("h_factors.rs");
fn mul(a: &Poly, b: &Poly) -> Poly {
    let mut p = vec![0; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            p[i + j] = (p[i + j] + x * y).rem_euclid(P);
        }
    }
    p
}
fn rev(mut l: Cap, mut h: Cap, rows: &M<W, Cap>) -> Option<W> {
    loop {
        let mut changed = false;
        for (w, r) in rows.iter().rev() {
            let z = if w == &[2, 2, 0, 0, 0] {
                1
            } else if [[2, 2, 2, 0, 0], [4, 0, 0, 0, 0], [3, 1, 1, 1, 1]].contains(w) {
                -1
            } else {
                0
            };
            let high = z + r
                .iter()
                .map(|(i, a)| i64::max(l[i] * a, h[i] * a))
                .sum::<i64>();
            if high < 0 {
                return Some(*w);
            }
            for (i, a) in r {
                let b = high - i64::max(l[i] * a, h[i] * a);
                while b + l[i] * a < 0 {
                    *l.get_mut(i).unwrap() += 1;
                    changed = true;
                }
                while b + h[i] * a < 0 {
                    *h.get_mut(i).unwrap() -= 1;
                    changed = true;
                }
                assert!(l[i] <= h[i]);
            }
        }
        if !changed {
            return None;
        }
    }
}
fn main() {
    let mut base = Cap::new();
    let mut inf = Cap::new();
    let mut q = M::new();
    for l in include_str!("h_det.log")
        .lines()
        .filter(|x| x.starts_with("table "))
    {
        let a = nums(l);
        let u = w(&a);
        let mut cols = vec![];
        for row in a[7..].chunks(a[6] as usize + 1) {
            let mut p = row.to_vec();
            trim(&mut p);
            cols.push(p);
        }
        let den = vec![P - 63, 1];
        let k = cols
            .iter()
            .filter(|x| !x.is_empty())
            .map(|x| ord(x, &den))
            .min()
            .unwrap();
        let mut v = vec![];
        for mut row in cols {
            for _ in 0..k {
                let (f, r) = div(row, &den);
                assert!(r.is_empty());
                row = f;
            }
            v.push(row.iter().rev().fold(0i64, |x, &y| (x * 63 + y) % P));
        }
        trim(&mut v);
        assert!(!v.is_empty());
        inf.insert(u, 1 + a[5] - v.len() as i64);
        base.insert(u, k);
        q.insert(u, v);
    }
    let mut cert = M::from([([10, 2, 2, 0, 0], 2), ([11, 3, 1, 1, 1], 1)]);
    for i in 0..4 {
        for s in std::fs::read_to_string(format!("h-common{i}.log"))
            .unwrap()
            .lines()
            .filter(|l| l.starts_with("common "))
        {
            let a = nums(s);
            assert_eq!(a[5] - a[8], a[9]);
            assert!(cert.insert(w(&a), a[9]).is_none());
        }
    }
    assert_eq!(
        cert,
        base.iter()
            .filter(|(_, x)| **x > 0)
            .map(|(&w, &x)| (w, x))
            .collect()
    );
    let mut extra = S::new();
    for l in include_str!("h_plus.log").lines() {
        let v = nums(l);
        assert_eq!(cert[&w(&v)], v[5]);
        assert_eq!(&v[6..8], &[0, 0]);
        extra.insert(w(&v));
    }
    assert_eq!(extra.len(), 31);
    let (_, rows) = prices();
    let mut pieces = split(q.values());
    pieces.insert(vec![1]);
    pieces.insert(vec![]);
    for (w, f) in &q {
        let mut check = vec![*f.last().unwrap()];
        for g in &pieces {
            for _ in 0..ord(f, g) {
                check = mul(&check, &gcd(g.clone(),vec![]));
            }
        }
        assert_eq!(check, *f, "{w:?}");
    }
    let zero = base.keys().map(|&w| (w, 0)).collect::<Cap>();
    let mut misses = 0;
    for g in &pieces {
        let e: Cap = q
            .iter()
            .map(|(&w, f)| (w, if g.is_empty() { inf[&w] } else { ord(f, g) }))
            .collect();
        let mut cap = base.clone();
        for (w, x) in &e {
            *cap.get_mut(w).unwrap() += x;
        }
        let one = rev(base.clone(), cap, &rows);
        assert!(one.is_some());
        let two = rev(zero.clone(), e.clone(), &rows);
        if two.is_none() {
            misses += 1;
            println!("miss {g:?} {e:?}");
        }
        println!("dec {one:?} {two:?} {g:?}");
    }
    println!(
        "common {} total {} literal {} plus unresolved {misses}",
        cert.len(),
        cert.values().sum::<i64>(),
        pieces.len()
    );
}
