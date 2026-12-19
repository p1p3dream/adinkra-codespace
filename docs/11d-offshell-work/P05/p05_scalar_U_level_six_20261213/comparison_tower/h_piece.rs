type Case = (i64, S<usize>, Poly);
fn pieces(reduced: bool) -> Vec<Case> {
    let mut seen = S::new();
    let mut cases = vec![];
    for shard in 0..4 {
        let f = std::fs::read_to_string(format!("h-proj{shard}.log")).unwrap();
        for l in f.lines() {
            let a = nums(l);
            if l.starts_with("base ") {
                assert!(seen.insert(a[0]));
                continue;
            }
            let (u, v) = l.split_once("} ").unwrap();
            let u = nums(u);
            let p = nums(v);
            cases.push((u[0], u[2..].iter().map(|v| *v as usize).collect(), p));
        }
    }
    assert_eq!(seen.len(), 102);
    let mut a = data();
    if reduced {
        for x in a.values_mut() {
            while ord(&x.1, &vec![P - 63, 1]) > 0 {
                x.1 = div(x.1.clone(), &vec![P - 63, 1]).0;
            }
        }
    }
    let parts = |mut v: Vec<Poly>, inf: S<usize>| {
        for p in &mut v {
            trim(p);
        }
        let mut sets = S::from([S::new(), inf]);
        for p in split(v.iter()) {
            sets.insert(
                v.iter()
                    .enumerate()
                    .filter(|(_, q)| ord(q, &p) > 0)
                    .map(|(i, _)| i)
                    .collect(),
            );
        }
        sets
    };
    let at = parts(a.values().map(|x| x.0.clone()).collect(), S::new());
    let asi = parts(
        a.values().map(|x| x.1.clone()).collect(),
        a.values()
            .enumerate()
            .filter(|(_, x)| x.4 > 0)
            .map(|(i, _)| i)
            .collect(),
    );
    for t in at {
        for s in &asi {
            cases.push((-1, t.union(s).copied().collect(), vec![]));
        }
    }
    let mut inf = S::new();
    let mut top = vec![];
    for (i, x) in a.values().enumerate() {
        assert_eq!(x.3, 0);
        let mut q = x.2.last().unwrap().clone();
        let mut prod = vec![0; q.len() + x.1.len() - 1];
        for (j, &v) in q.iter().enumerate() {
            for (k, &y) in x.1.iter().enumerate() {
                prod[j + k] = (prod[j + k] + v * y) % P;
            }
        }
        if *prod.last().unwrap() == 0 || x.4 > 0 {
            inf.insert(i);
        }
        trim(&mut q);
        top.push(prod);
    }
    for s in parts(top, inf) {
        cases.push((-2, s, vec![]));
    }
    cases
}
fn support(u: &S<usize>, t: &[W], rows: &M<W, Cap>, idx: i64, cap: i64) -> Option<S<usize>> {
    let mut lo = vec![0; t.len()];
    let mut hi = lo.clone();
    if idx >= 0 {
        lo[idx as usize] = 1;
    }
    for &i in u {
        hi[i] = cap;
    }
    let pos = u.iter().copied().collect::<Vec<_>>();
    let ineq = rows
        .iter()
        .map(|(&h, r)| {
            let z = if h == [2, 2, 0, 0, 0] {
                1
            } else if [[4, 0, 0, 0, 0], [3, 1, 1, 1, 1], [2, 2, 2, 0, 0]].contains(&h) {
                -1
            } else {
                0
            };
            (
                z,
                pos.iter()
                    .filter_map(|&i| r.get(&t[i]).map(|&v| (i, v)))
                    .collect::<Vec<_>>(),
            )
        })
        .filter(|(z, v)| *z < 0 || !v.is_empty())
        .collect::<Vec<_>>();
    loop {
        let mut change = false;
        for (z, r) in &ineq {
            let best = *z
                + r.iter()
                    .map(|&(i, v)| v * if v > 0 { hi[i] } else { lo[i] })
                    .sum::<i64>();
            if best < 0 {
                return None;
            }
            for &(i, v) in r {
                if hi[i] - lo[i] > best / v.abs() {
                    change = true;
                    if v > 0 {
                        lo[i] = hi[i] - best / v;
                    } else {
                        hi[i] = lo[i] + best / (-v);
                    }
                }
            }
        }
        if !change {
            break;
        }
    }
    Some(pos.into_iter().filter(|&i| hi[i] > 0).collect())
}
