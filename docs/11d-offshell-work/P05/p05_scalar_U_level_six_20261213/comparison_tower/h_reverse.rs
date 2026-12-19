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
include!("h_piece.rs");
include!("h_projlib.rs");
fn main() {
    let a = data();
    let r = projectors();
    let (_, rows) = prices();
    let ws = a.keys().copied().collect::<Vec<_>>();
    let d = a.values().collect::<Vec<_>>();
    let mut info = M::new();
    for j in 0..4 {
        for l in std::fs::read_to_string(format!("h-proj{j}.log"))
            .unwrap()
            .lines()
            .filter(|s| s.starts_with("base "))
        {
            let v = nums(l);
            let i = v[0] as usize;
            let h = w(&v[1..]);
            assert!(![[0; 5], [1; 5], [2, 2, 0, 0, 0]].contains(&h));
            assert!(rows[&h][&ws[i]] < 0);
            let js = ws
                .iter()
                .enumerate()
                .filter(|(_, w)| rows[&h].get(*w).unwrap_or(&0) > &0)
                .map(|(k, _)| k)
                .collect::<Vec<_>>();
            assert_eq!(v[7..], js.iter().map(|&i| i as i64).collect::<Vec<_>>());
            info.insert(i, js);
        }
    }
    let mut part = M::<usize, S<Poly>>::new();
    let mut decisions = S::new();
    let mut n = [0; 3];
    for (i, x, p) in pieces(true) {
        if i < 0 {
            decisions.insert((i, x));
            n[(-i) as usize] += 1;
        } else {
            part.entry(i as usize).or_default().insert(p);
            n[0] += 1;
        }
    }
    for i in 0..166 {
        if d[i].2.len() == 1 {
            continue;
        }
        let mut polys = vec![vec![]; 166];
        let high = tr(&d[i].2).pop().unwrap();
        let loss = d[i]
            .2
            .iter()
            .map(|v| v.iter().rev().fold(0, |x, y| (63 * x + y) % P))
            .collect::<Vec<_>>();
        let mut loss = shift(&loss);
        trim(&mut loss);
        for j in 0..166 {
            if i == j {
                continue;
            }
            let (t, s, g, _, inf) = d[j];
            if t.len() > 1 {
                polys[j].push(shift(t));
            }
            if *inf > 0 {
                polys[j].push(shift(&high));
            }
            if g.len() > 1 {
                polys[j].push(r[&(i, j)].clone());
            }
            if s.len() > 1 {
                let mut f = r[&(i, 166 + j)].clone();
                for _ in 0..ord(s, &vec![P - 63, 1]) {
                    let (q, b) = div(f, &loss);
                    assert!(b.is_empty());
                    f = q;
                }
                polys[j].push(f);
            }
        }
        let ps = part.remove(&i).unwrap_or_default();
        for &j in &info[&i] {
            for f in &polys[j] {
                let mut q = sq(f);
                for p in &ps {
                    if q.len() < 2 {
                        break;
                    }
                    let g = common(&q, p);
                    if g.len() > 1 {
                        q = div(q, &g).0;
                    }
                }
                assert_eq!(q.len(), 1);
            }
        }
        for p in ps {
            let x = (0..166)
                .filter(|&j| i == j || polys[j].iter().any(|f| common(&p, f).len() > 1))
                .collect::<S<_>>();
            if !info[&i].iter().any(|j| x.contains(j)) {
                continue;
            }
            decisions.insert((i as i64, x));
        }
    }
    assert!(part.is_empty());
    let mut special = 0;
    for (i, x) in &decisions {
        let mut l = ws.iter().map(|&w| (w, 0)).collect::<Cap>();
        let mut h = l.clone();
        if *i >= 0 {
            l.insert(ws[*i as usize], 1);
        }
        let pair = x == &S::from([1, 7]);
        if pair {
            special += 1;
        }
        for &j in x {
            h.insert(ws[j], if pair { 1 } else { 81 });
        }
        let small = rows
            .iter()
            .filter_map(|(&w, r)| {
                let mut z = Cap::new();
                for &j in x {
                    if let Some(&v) = r.get(&ws[j]) {
                        z.insert(ws[j], v);
                    }
                }
                if !z.is_empty() || [[2, 2, 2, 0, 0], [3, 1, 1, 1, 1], [4, 0, 0, 0, 0]].contains(&w)
                {
                    Some((w, z))
                } else {
                    None
                }
            })
            .collect::<M<_, _>>();
        assert!(rev(l, h, &small).is_some(), "{i} {x:?}");
    }
    println!("reversed: {n:?} blocks, {} unique tests after partner removal; {special} derivative controls, all excluded",decisions.len());
}
