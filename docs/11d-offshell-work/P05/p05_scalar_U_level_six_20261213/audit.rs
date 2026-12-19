use std::collections::BTreeMap as Map;
type W = [i8; 5];
type M = Map<W, i64>;
type Col = Map<u64, i64>;
fn change(w: W, v: W, sign: i8) -> W {
    std::array::from_fn(|i| w[i] + sign * v[i])
}
fn w(i: u8) -> W {
    std::array::from_fn(|j| 2 * ((i >> j & 1) as i8) - 1)
}
fn weights() -> Vec<M> {
    let mut tab = vec![M::new(); 7];
    tab[0].insert([0; 5], 1);
    for i in 0..32 {
        for j in (1..7).rev() {
            for (a, n) in tab[j - 1].clone() {
                *tab[j].entry(change(a, w(i), 1)).or_default() += n;
            }
        }
    }
    for layer in &mut tab {
        for i in 0..5 {
            for j in i..5 {
                for b in if i == j { vec![0] } else { vec![-2, 2] } {
                    let mut d = [0; 5];
                    d[j] = b;
                    d[i] = 2;
                    for (v, n) in layer.clone() {
                        *layer.entry(change(v, d, -1)).or_default() -= n;
                    }
                    layer.retain(|_, n| *n != 0);
                }
            }
        }
        layer.retain(|v, _| v[4] >= 0 && v.windows(2).all(|a| a[0] >= a[1]));
    }
    tab
}
fn add(a: &mut Col, b: &Col, c: i64, p: i64) {
    for (&i, &n) in b {
        let t = a.entry(i).or_default();
        *t = (*t + n * c).rem_euclid(p);
        if *t == 0 {
            a.remove(&i);
        }
    }
}
fn inv(x: i64, p: i64) -> i64 {
    let mut z = x;
    let mut e = p - 2;
    let mut r = 1;
    while e > 0 {
        if e & 1 == 1 {
            r = r * z % p;
        }
        z = z * z % p;
        e /= 2;
    }
    r
}
fn enumerate(lo: u8, at: u64, n: i8, t: W, m: &mut Vec<u64>) {
    if t.iter().any(|&j| j.abs() > n) {
        return;
    }
    if n == 0 {
        m.push(at);
        return;
    }
    for s in lo..32 {
        enumerate(s + 1, at | 1 << s, n - 1, change(t, w(s), -1), m);
    }
}
fn high(n: i8, v: W, p: i64) -> Vec<Col> {
    let mut ms = vec![];
    enumerate(0, 0, n, v, &mut ms);
    let mut piv = Map::<u64, (Col, Col)>::new();
    let mut ans = vec![];
    for x in ms.into_iter().rev() {
        let mut z = Col::new();
        for s in 0..32 {
            if x >> s & 1 == 0 {
                continue;
            }
            for a in 0..5 {
                let t = if a == 4 {
                    s | 16
                } else if (s >> a) & 3 == 2 {
                    s - (1 << a)
                } else {
                    continue;
                };
                if x >> t & 1 != 0 {
                    continue;
                }
                let swaps = (s.min(t) + 1..s.max(t)).filter(|i| x >> i & 1 == 1).count();
                z.insert(
                    (a as u64 + 1) << 32 | x ^ (1 << s) ^ (1 << t),
                    if swaps % 2 == 0 { 1 } else { p - 1 },
                );
            }
        }
        let mut y = Col::from([(x, 1)]);
        while let Some((&k, &t)) = z.first_key_value() {
            if let Some((b, c)) = piv.get(&k) {
                add(&mut z, b, -t, p);
                add(&mut y, c, -t, p);
            } else {
                let r = inv(t, p);
                for n in z.values_mut().chain(y.values_mut()) {
                    *n = *n * r % p;
                }
                piv.insert(k, (z.clone(), y.clone()));
                break;
            }
        }
        if z.is_empty() {
            ans.push(y);
        }
    }
    ans
}
fn edge(x: &Col, y: &Col, weight: W, p: i64) -> i64 {
    let Some(i) = (0..32).find(|&j| w(j) == weight) else {
        return 0;
    };
    let mut s = 0;
    for (&a, &v) in y {
        if a >> i & 1 == 0 {
            continue;
        }
        if let Some(&u) = x.get(&(a ^ (1 << i))) {
            let b = (0..i).filter(|j| a >> j & 1 != 0).count();
            s = (s + u * v * if b % 2 == 1 { -1 } else { 1 }) % p;
        }
    }
    s.rem_euclid(p)
}
fn main() {
    let t = weights();
    let l = [4, 4, 2, 2, 2];
    assert_eq!(t[6][&l], 2);
    let dim = |w: W| {
        let f = |u: W| {
            let mut z = 1i128;
            for i in 0..5 {
                let a = i128::from(u[i]);
                z *= a;
                for j in 0..i {
                    z *= i128::from(u[j]).pow(2) - a * a;
                }
            }
            z
        };
        let r = [9, 7, 5, 3, 1];
        f(change(w, r, 1)) / f(r)
    };
    let mut nc = vec![];
    for a in &t {
        nc.push(a.iter().map(|(v, n)| dim(*v) * (*n as i128)).sum::<i128>());
    }
    assert_eq!(nc, [1, 32, 496, 4960, 35960, 201376, 906192]);
    println!("Weyl dimensions {nc:?}, marker multiplicity 2");
    for p in [65521, 65537] {
        let h = high(6, l, p);
        assert_eq!(h.len(), 2);
        let mut prev = vec![];
        for (d, z) in t[..6].iter().enumerate() {
            let mut row = Map::new();
            for (&v, &n) in z {
                assert_eq!(n, 1);
                let b = high(d as i8, v, p);
                assert_eq!(b.len(), 1);
                row.insert(v, b[0].clone());
            }
            prev.push(row);
        }
        let mut edges = vec![];
        let mut costs = Map::new();
        for (&v, z) in &prev[5] {
            let a = edge(z, &h[0], change(l, v, -1), p);
            let b = edge(z, &h[1], change(l, v, -1), p);
            if a == 0 && b == 0 {
                continue;
            }
            let u = if a == 0 { p } else { inv(a, p) * b % p };
            *costs.entry(u).or_insert(0) += dim(v);
            edges.push((v, u));
        }
        assert_eq!(edges.len(), 8);
        assert_eq!(costs.len(), 7);
        let mut best = 999999;
        let mut fifth = 999999;
        for &u in costs.keys() {
            let mut cur: Vec<W> = edges.iter().filter(|e| e.1 != u).map(|x| x.0).collect();
            let n = cur.iter().map(|&w| dim(w)).sum::<i128>();
            fifth = fifth.min(n);
            let mut d = n + dim(l);
            for i in (0..=4).rev() {
                cur = prev[i]
                    .iter()
                    .filter(|(&a, x)| {
                        cur.iter()
                            .any(|&b| edge(x, &prev[i + 1][&b], change(b, a, -1), p) != 0)
                    })
                    .map(|(&a, _)| a)
                    .collect();
                d += cur.iter().map(|&w| dim(w)).sum::<i128>();
            }
            best = best.min(d);
        }
        assert_eq!((fifth, best), (109824, 168432));
        println!("mod {p}: 8 active neighbors in 7 slope classes, minima {fifth} / {best}");
    }
}
