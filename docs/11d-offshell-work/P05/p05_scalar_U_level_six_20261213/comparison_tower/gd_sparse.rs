fn sparse(cols: &[usize]) -> (Vec<V>, usize) {
    use std::collections::BTreeSet as Set;
    let mut eq = Map::<usize, V>::new();
    for &i in cols {
        for j in 0..4 {
            for (h, n) in act(i, j) {
                inc(eq.entry(h * 4 + j).or_default(), i, n)
            }
        }
    }
    let mut rows: Vec<_> = eq.into_values().collect();
    let mut ids = Map::<usize, Set<usize>>::new();
    let mut queue = Set::new();
    for (k, z) in rows.iter().enumerate() {
        queue.insert((z.len(), k));
        for &i in z.keys() {
            ids.entry(i).or_default().insert(k);
        }
    }
    let mut piv = vec![];
    let mut cost = 0;
    let mut free: Set<_> = cols.iter().copied().collect();
    while !queue.is_empty() {
        let (_, k, i) = queue
            .iter()
            .take(48)
            .map(|&(n, k)| {
                let (&i, d) = rows[k]
                    .keys()
                    .map(|i| (i, ids[i].len()))
                    .min_by_key(|x| x.1)
                    .unwrap();
                ((n - 1) * (d - 1), k, i)
            })
            .min()
            .unwrap();
        let mut v = std::mem::take(&mut rows[k]);
        queue.remove(&(v.len(), k));
        for h in v.keys() {
            ids.get_mut(h).unwrap().remove(&k);
        }
        let s = inv(v[&i]);
        scale(&mut v, s);
        free.remove(&i);
        let list: Vec<_> = ids[&i].iter().copied().collect();
        for j in list {
            let a = &mut rows[j];
            let n = a[&i];
            cost += v.len();
            assert!(cost < 15000000, "sparse block bound");
            queue.remove(&(a.len(), j));
            for (&x, &c) in &v {
                let p = a.contains_key(&x);
                inc(a, x, -c * n);
                if !a.contains_key(&x) {
                    ids.get_mut(&x).unwrap().remove(&j);
                } else if !p {
                    ids.get_mut(&x).unwrap().insert(j);
                }
            }
            if !a.is_empty() {
                queue.insert((a.len(), j));
            }
        }
        piv.push((i, v));
    }
    let mut out = vec![];
    for x in free {
        let mut v = V::from([(x, 1)]);
        for (i, z) in piv.iter().rev() {
            let mut t = 0;
            for (&h, &n) in z {
                t = (t + n * v.get(&h).copied().unwrap_or(0)) % P
            }
            inc(&mut v, *i, -t)
        }
        out.push(v)
    }
    (out, cost)
}
