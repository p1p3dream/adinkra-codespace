include!("gd_linear.rs");
fn cols9(h: usize, g: &Vector) -> Vec<usize> {
    let mut m = Map::<W, Vec<usize>>::new();
    for i in 1..=11 {
        for j in i..=11 {
            let b = add(g.weight[i - 1], g.weight[j - 1]);
            m.entry(add(HIGH[h], b).map(|v| -v))
                .or_default()
                .push((i << 32) | (j << 36));
        }
    }
    let mut a = Map::<(W, usize), Vec<usize>>::new();
    for x in 0..65536usize {
        let n = x.count_ones() as usize;
        if n <= 9 {
            a.entry((ext(x), n)).or_default().push(x)
        }
    }
    let mut out = vec![];
    let mut counts = Map::new();
    for (w, tags) in m {
        let mut n = 0;
        for y in 0..65536usize {
            let l = y.count_ones() as usize;
            if l > 9 {
                continue;
            }
            let z = add(w, ext(y << 16).map(|v| -v));
            if let Some(xs) = a.get(&(z, 9 - l)) {
                n += xs.len();
                for &t in &tags {
                    for &x in xs {
                        out.push((y << 16) | t | x)
                    }
                }
            }
        }
        let mut a = w;
        if h == 0 {
            a.sort()
        } else {
            a[0..2].sort();
            a[2..5].sort()
        }
        *counts.entry(a).or_insert(0) += n * tags.len();
    }
    println!("h{h} total {} {counts:?}", out.len());
    out
}
// The upper byte encodes a symmetric vector monomial, using one-based letter indices.
fn tag(a: usize, b: usize) -> usize {
    a.min(b) + 16 * a.max(b)
}
fn der(g: &Vector, t: usize, j: usize) -> V {
    let x = t % 16;
    let y = t / 16;
    let mut z = V::new();
    for (a, b) in [(x, y), (y, x)] {
        for (&r, &n) in &g.act[j][a - 1] {
            inc(&mut z, tag(b, r + 1), n)
        }
    }
    z
}
type Chain = Map<usize, V>;
fn layers(g: &Vector) -> Vec<usize> {
    let mut v: Vec<_> = (1..=11)
        .flat_map(|i| (i..=11).map(move |j| tag(i, j)))
        .collect();
    let h = |&t: &usize| {
        add(g.weight[t % 16 - 1], g.weight[t / 16 - 1])
            .iter()
            .enumerate()
            .map(|(i, &n)| n as i32 * (5 - i as i32))
            .sum::<i32>()
    };
    v.sort_by_key(|t| -h(t));
    for &t in &v {
        for j in 0..5 {
            for r in der(g, t, j + 5).keys() {
                assert!(h(r) < h(&t))
            }
        }
    }
    v
}
fn step(g: &Vector, old: &[Chain], t: usize, cols: &[usize], ord: &[usize]) -> (Vec<Chain>, usize) {
    let mut u = cols.to_vec();
    let mut aux = vec![];
    for (i, col) in old.iter().enumerate() {
        let mut rhs: Vec<_> = (0..5).map(|_| V::new()).collect();
        for (&p, v) in col {
            for j in 0..5 {
                if let Some(&s) = der(g, p, j + 5).get(&t) {
                    ax(&mut rhs[j], v, s)
                }
            }
        }
        aux.push(rhs);
        u.push((1 << 32) + i)
    }
    let (sol, cost) = sparse(&u, |x, j| {
        if x > MASK {
            aux[x & MASK][j].clone()
        } else {
            tr(x, j + 5, None)
        }
    });
    let mut out = vec![];
    for a in sol {
        let mut o = Chain::new();
        let mut cur = V::new();
        let mut p = V::new();
        for (&x, &n) in &a {
            if x > MASK {
                inc(&mut p, x & MASK, n)
            } else {
                inc(&mut cur, x, n)
            }
        }
        for j in 0..5 {
            let mut r = apply(&cur, |x| tr(x, j + 5, None));
            for (&i, &n) in &p {
                ax(&mut r, &aux[i][j], n)
            }
            assert!(r.is_empty());
        }
        if p.len() == 1 && p.values().next() == Some(&1) {
            o = old[*p.keys().next().unwrap()].clone()
        } else {
            for &l in ord {
                for (&i, &n) in &p {
                    if let Some(r) = old[i].get(&l) {
                        ax(o.entry(l).or_default(), r, n)
                    }
                }
            }
        }
        if !cur.is_empty() {
            o.insert(t, cur);
        }
        out.push(o)
    }
    (out, cost)
}
fn save(file: &str, a: &[Chain], done: usize) {
    use std::io::Write;
    let mut w = std::io::BufWriter::new(std::fs::File::create(format!("{file}.new")).unwrap());
    for i in [done, a.len()] {
        w.write_all(&i.to_le_bytes()).unwrap()
    }
    for x in a {
        w.write_all(&x.len().to_le_bytes()).unwrap();
        for (t, y) in x {
            for r in [*t, y.len()] {
                w.write_all(&r.to_le_bytes()).unwrap()
            }
            for (&i, &n) in y {
                w.write_all(&i.to_le_bytes()).unwrap();
                w.write_all(&n.to_le_bytes()).unwrap()
            }
        }
    }
    w.flush().unwrap();
    drop(w);
    std::fs::rename(format!("{file}.new"), file).unwrap()
}
fn main() {
    let h: usize = std::env::args().nth(1).unwrap().parse().unwrap();
    let file = std::env::args().nth(2).unwrap();
    assert!(h <= 1 && !std::path::Path::new(&file).exists());
    let g = vector();
    let ord = layers(&g);
    let mut blocks = Map::<usize, Vec<usize>>::new();
    for x in cols9(h, &g) {
        blocks.entry(x >> 32).or_default().push(x & MASK)
    }
    let mut a = vec![];
    for (i, &t) in ord.iter().enumerate() {
        let u = blocks.remove(&t).unwrap_or_default();
        let (b, cost) = step(&g, &a, t, &u, &ord[..i]);
        println!(
            "{i} tag {t} cols {} solutions {} updates {cost}",
            u.len(),
            b.len()
        );
        a = b;
        if (i + 1) % 6 == 0 {
            save(&file, &a, i + 1)
        }
    }
    assert!(blocks.is_empty());
    assert_eq!(a.len(), [6, 9][h]);
    assert_eq!(ord.last(), Some(&tag(10, 10)));
    let f = cover();
    let mut u = Frame::default();
    let mut v = Frame::default();
    for (i, col) in a.iter().enumerate() {
        let z = emit(
            &f,
            h,
            col.get(&tag(10, 10)).unwrap_or(&V::new()),
            None,
            None,
        );
        u.push(
            z.iter()
                .filter(|(m, _)| **m >> 40 != 0)
                .map(|(&x, &n)| (x, n))
                .collect(),
            i,
        );
        v.push(z, i);
    }
    println!(
        "h{h} harmonic correction G rank {} joint rank {}",
        u.0.len(),
        v.0.len()
    );
}
