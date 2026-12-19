include!("jscalar_model.rs");
fn tags(mut t: usize) -> Vec<usize> {
    let mut z = vec![];
    while t != 0 {
        z.push(t % 16 - 1);
        t /= 16
    }
    z
}
fn pack(mut a: Vec<usize>) -> usize {
    a.sort_unstable();
    a.into_iter().rev().fold(0, |x, i| 16 * x + i + 1)
}
fn op(x: usize, j: usize, g: &Vector) -> V {
    let mut out = V::new();
    for (m, y) in tr(x & MASK, j, None) {
        inc(&mut out, (x & !MASK) | m, y)
    }
    let mut a = tags(x >> 32);
    for i in 0..a.len() {
        let h = a[i];
        for (&l, &v) in &g.act[j][h] {
            a[i] = l;
            inc(&mut out, (x & MASK) | (pack(a.clone()) << 32), v)
        }
        a[i] = h;
    }
    out
}
fn inputs(h: usize, d: usize, r: usize, g: &Vector) -> Vec<V> {
    fn fill(i: usize, d: usize, x: usize, b: &mut Map<W, Vec<usize>>) {
        if d == 0 {
            b.entry(ext(x)).or_default().push(x);
            return;
        }
        for j in i..=32 - d {
            fill(j + 1, d - 1, x ^ (1usize << j), b)
        }
    }
    let mut allowed = Map::<W, Vec<usize>>::new();
    fn sel(
        i: usize,
        d: usize,
        a: &mut Vec<usize>,
        g: &Vector,
        h: usize,
        out: &mut Map<W, Vec<usize>>,
    ) {
        if d == 0 {
            let w = a
                .iter()
                .fold(HIGH[h], |w, &i| add(w, g.weight[i]))
                .map(|x| -x);
            out.entry(w).or_default().push(pack(a.clone()));
            return;
        }
        for j in i..11 {
            a.push(j);
            sel(j, d - 1, a, g, h, out);
            a.pop();
        }
    }
    sel(0, r, &mut vec![], g, h, &mut allowed);
    let mut z = Map::<W, Vec<usize>>::new();
    let mut lo = Map::new();
    let mut hi = Map::new();
    for x in 0..65536usize {
        let y = x << 16;
        lo.entry((x.count_ones() as usize, ext(x)))
            .or_insert_with(Vec::new)
            .push(x);
        hi.entry((y.count_ones() as usize, ext(y)))
            .or_insert_with(Vec::new)
            .push(y);
    }
    for (&w, _) in &allowed {
        for (&(n, a), v) in &lo {
            if n <= d {
                if let Some(u) = hi.get(&(d - n, add(w, a.map(|i| -i)))) {
                    for l in v {
                        for t in u {
                            z.entry(w).or_default().push(*l | *t);
                        }
                    }
                }
            }
        }
    }
    let mut cols = vec![];
    for (w, t) in allowed {
        if let Some(ms) = z.get(&w) {
            for q in t {
                for &m in ms {
                    cols.push((q << 32) | m)
                }
            }
        }
    }
    let (basis, n) = sparse(&cols, |x, j| op(x, j + 5, g));
    println!(
        "input {d} h{h} width {} mult {} cost {n}",
        cols.len(),
        basis.len()
    );
    for v in &basis {
        for j in 5..10 {
            assert!(apply(v, |x| op(x, j, g)).is_empty());
        }
    }
    basis
}
fn c(a: &V, i: usize, v: &Vector, mutate: bool) -> V {
    let mut z = V::new();
    for (&x, &n) in a {
        for (m, w) in diff(x, i, None) {
            inc(&mut z, m, w * n)
        }
        for &(r, k) in &v.mul[i] {
            let m = r & MASK;
            if x & m != 0 {
                continue;
            }
            let mut t = tags(x >> 32);
            t.push((r >> 32) - 1);
            inc(
                &mut z,
                (x & MASK) | m | (pack(t) << 32),
                s(x & (m - 1)) * n * k * if mutate { -1 } else { 1 },
            )
        }
    }
    z
}
