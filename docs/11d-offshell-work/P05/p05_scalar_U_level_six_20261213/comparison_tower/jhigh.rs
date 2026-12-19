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
    let mut z = Map::<W, Vec<usize>>::new();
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
    fill(0, 32 - d, MASK, &mut z);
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
fn read(f: &[Cover; 2], h: usize, a: &V, g: &Vector) -> [V; 3] {
    let mut z: [V; 3] = Default::default();
    if h == 0 {
        z[0] = c(&c(a, 31, g, false), 15, g, false)
    }
    let mut cache = Map::from([(vec![], a.clone())]);
    let mut work = 0;
    for i in 0..2 {
        for (&(u, v), row) in &f[i].terms {
            let mut q = V::new();
            for (&l, &n) in row {
                let (b, p) = &f[i].words[l];
                if *b != h {
                    continue;
                }
                for k in 1..=p.len() {
                    if !cache.contains_key(&p[..k]) {
                        let x = &cache[&p[..k - 1]];
                        work += x.len();
                        assert!(work < 15000000);
                        let d = apply(x, |m| op(m, p[k - 1], g));
                        cache.insert(p[..k].to_vec(), d);
                    }
                }
                work += cache[p].len();
                assert!(work < 15000000);
                ax(&mut q, &cache[p], n);
            }
            ax(&mut z[1 + i], &c(&c(&q, v, g, false), u, g, false), 1)
        }
    }
    println!(
        "read h{h} support {:?} work {work}",
        z.each_ref().map(|v| v.len())
    );
    z
}
fn main() {
    let d: usize = std::env::args().nth(1).unwrap().parse().unwrap();
    assert!([25, 27].contains(&d));
    let g = vector();
    let f = [0, 1].map(|i| line_cover(&format!("row1408_{i}.tsv")));
    assert_eq!(f[0].words, f[1].words);
    let mut cols = vec![];
    for r in 0..=(32 - d) / 2 {
        for h in 0..2 {
            for a in inputs(h, d + 2 * r, r, &g) {
                let z = read(&f, h, &a, &g);
                for w in &z {
                    assert!(w
                        .keys()
                        .all(|&m| (m & MASK).count_ones() as usize + 2
                            == d + 2 * tags(m >> 32).len()));
                }
                cols.push((r, h, z));
            }
        }
    }
    let mut rows = Map::new();
    for (j, (_, _, v)) in cols.iter().enumerate() {
        for k in 0..3 {
            for (&m, &n) in &v[k] {
                let r = rows
                    .entry((k == 0, m))
                    .or_insert_with(|| vec![[0i64; 2]; cols.len()]);
                r[j][usize::from(k == 2)] = n;
            }
        }
    }
    let mut b = Frame::default();
    let mut kept = 0;
    for ((isj, m), v) in rows {
        let mut t = V::new();
        for (i, &[x, y]) in v.iter().enumerate() {
            inc(&mut t, i * 2, x);
            inc(&mut t, i * 2 + 1, y);
        }
        if b.push(t, kept) {
            println!("row {isj} {m} {v:?}");
            kept += 1
        }
    }
    println!(
        "columns {:?} rows {kept}",
        cols.iter().map(|z| (z.0, z.1)).collect::<Vec<_>>()
    );
}
