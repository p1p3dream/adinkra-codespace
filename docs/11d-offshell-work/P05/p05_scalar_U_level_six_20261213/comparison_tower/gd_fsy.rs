include!("gd_linear.rs");
fn compressed(cols: &[usize], act: impl Fn(usize, usize) -> V) -> (Vec<V>, usize) {
    use std::collections::BTreeSet as Set;
    let mut eq = Map::<usize, V>::new();
    for &i in cols {
        for j in 0..5 {
            for (h, n) in act(i, j) {
                inc(eq.entry(h * 5 + j).or_default(), i, n)
            }
        }
    }
    let mut cr = Set::new();
    for mut a in eq.into_values() {
        if let Some((_, &n)) = a.first_key_value() {
            scale(&mut a, inv(n));
            for c in a.values_mut() {
                *c = c.rem_euclid(P)
            }
            cr.insert(a);
        }
    }
    println!("primitive rows {}", cr.len());
    let mut rows: Vec<_> = cr.into_iter().collect();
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
fn swap(x: usize, i: usize) -> (usize, i64) {
    let mut p = x;
    let mut m = 0;
    let mut a = 1;
    while p != 0 {
        let t = p.trailing_zeros() as usize;
        p &= p - 1;
        let u = match t >> i & 3 {
            1 => {
                a *= -1;
                t ^ (3 << i)
            }
            2 => t ^ (3 << i),
            _ => t,
        };
        a *= s(m >> u);
        m |= 1 << u;
    }
    (m, a)
}
fn main() {
    let mut ar = std::env::args().skip(1);
    let k: i8 = ar.next().unwrap().parse().unwrap();
    let ghost: usize = ar.next().unwrap().parse().unwrap();
    let name = ar.next().unwrap();
    assert!(!std::path::Path::new(&name).exists());
    assert!([1, 3, 5].contains(&k) && (2..=4).contains(&ghost));
    let mut w = [-(ghost as i8); 5];
    let t = 14;
    assert_eq!((k, ghost), (3, 4));
    let h = 0;
    assert_eq!(h, 0);
    w[0] += 2 * k;
    let r = [0, 6, 7, 8, 9];
    let mut left = Map::<(usize, W), Vec<usize>>::new();
    for x in 0..65536usize {
        left.entry((x.count_ones() as usize, ext(x)))
            .or_default()
            .push(x)
    }
    let mut blocks = Map::new();
    for y in 0..65536usize {
        let l = y.count_ones() as usize;
        if l > t {
            continue;
        }
        let a = add(w, ext(y << 16).map(|v| -v));
        if let Some(xs) = left.get(&(t - l, a)) {
            for &x in xs {
                blocks.insert(x | (y << 16), false);
            }
        }
    }
    let mut cols = vec![];
    let mut bank = Map::<usize, V>::new();
    for x in blocks.keys().copied().collect::<Vec<_>>() {
        if blocks[&x] {
            continue;
        }
        let mut f = V::from([(x, 1)]);
        let mut ok = true;
        let mut q = vec![x];
        while let Some(y) = q.pop() {
            *blocks.get_mut(&y).unwrap() = true;
            for j in 1 + h..4 {
                let (z, n) = swap(y, j);
                let v = f[&y] * n;
                if let Some(&c) = f.get(&z) {
                    if c != v {
                        ok = false
                    }
                } else {
                    f.insert(z, v);
                    q.push(z)
                }
            }
        }
        if ok {
            cols.push(x);
            bank.insert(x, f);
        }
    }
    println!(
        "theta{t} k{k} ghost{ghost} weight {w:?} raw {} orbits {}",
        blocks.len(),
        cols.len()
    );
    let (b, cost) = compressed(&cols, |i, j| apply(&bank[&i], |m| tr(m, r[j], None)));
    println!("work {cost} nullity {}", b.len());
    assert_eq!(
        b.len(),
        match k {
            1 => 5,
            3 => 15,
            5 => 11,
            _ => unreachable!(),
        }
    );
    let mut joint = Frame::default();
    let mut gg = Frame::default();
    let mut file = std::io::BufWriter::new(std::fs::File::create_new(&name).unwrap());
    use std::io::Write;
    for (i, c) in b.iter().enumerate() {
        let v = apply(c, |x| bank[&x].clone());
        for &j in &r {
            assert!(apply(&v, |m| tr(m, j, None)).is_empty())
        }
        for (&x, &n) in &v {
            write!(&mut file, "{x}:{n} ").unwrap()
        }
        writeln!(&mut file).unwrap();
        let z = apply(&v, |x| diff(x, 31, None));
        gg.push(
            z.iter()
                .filter(|(m, _)| **m >> 40 != 0)
                .map(|(&x, &n)| (x, n))
                .collect(),
            i,
        );
        joint.push(z, i);
    }
    file.flush().unwrap();
    println!("unused {} next rank {}", gg.0.len(), joint.0.len());
}
