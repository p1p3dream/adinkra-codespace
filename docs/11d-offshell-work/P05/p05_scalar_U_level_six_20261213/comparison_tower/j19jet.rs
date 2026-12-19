include!("j21core.rs");
fn cstar(x: usize, i: usize, g: &Vector) -> V {
    let mut v = V::new();
    if x >> i & 1 == 0 {
        inc(&mut v, x | (1 << i), s(x & ((1 << i) - 1)))
    }
    for &(r, n) in &g.mul[i] {
        let m = r & MASK;
        if x & m == 0 {
            continue;
        }
        let mut t = tags(x >> 32);
        if let Some(j) = t.iter().position(|&y| y + 1 == r >> 32) {
            t.remove(j);
            inc(
                &mut v,
                ((x & MASK) ^ m) | (pack(t) << 32),
                s(x & (m - 1)) * n,
            );
        }
    }
    v
}
fn ostar(x: usize, j: usize, g: &Vector) -> V {
    let mut v = V::new();
    for (m, y) in tr(x & MASK, j + 5, None) {
        inc(&mut v, (x & !MASK) | m, y)
    }
    let mut t = tags(x >> 32);
    for k in 0..t.len() {
        let orig = t[k];
        if k > 0 && orig == t[k - 1] {
            continue;
        }
        for (r, a) in g.act[j].iter().enumerate() {
            if let Some(&n) = a.get(&orig) {
                t[k] = r;
                let count = t.iter().filter(|&&u| u == r).count() as i64;
                inc(&mut v, (x & MASK) | (pack(t.clone()) << 32), n * count % P);
                t[k] = orig;
            }
        }
    }
    v
}
fn bank(path: &str) -> Vec<(usize, usize, V)> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter_map(|s| s.strip_prefix("vec "))
        .map(|s| {
            let a: Vec<i64> = s
                .split(|c: char| !c.is_ascii_digit() && c != '-')
                .filter(|s| !s.is_empty())
                .map(|x| x.parse().unwrap())
                .collect();
            (
                a[0] as usize,
                a[1] as usize,
                a[2..]
                    .chunks_exact(2)
                    .map(|x| (x[0] as usize, x[1]))
                    .collect(),
            )
        })
        .collect()
}
fn eval(f: &Cover, x: usize, g: &Vector, cols: &[(usize, usize, V)]) -> (Vec<i64>, usize) {
    let mut a = Map::<(usize, Vec<usize>), V>::new();
    let mut work = 0;
    for (&(i, j), r) in &f.terms {
        let row = apply(&cstar(x, i, g), |m| cstar(m, j, g));
        if row.is_empty() {
            continue;
        }
        for (&l, &n) in r {
            ax(a.entry(f.words[l].clone()).or_default(), &row, n)
        }
    }
    let mut z = [V::new(), V::new()];
    while let Some(((h, mut p), row)) = a.pop_last() {
        work += row.len();
        assert!(work < 15000000);
        if let Some(j) = p.pop() {
            let r = apply(&row, |m| ostar(m, j, g));
            ax(a.entry((h, p)).or_default(), &r, 1)
        } else {
            z[h] = row;
        }
    }
    (
        cols.iter()
            .map(|(_, h, v)| {
                v.iter().fold(0, |s, (i, n)| {
                    (s + z[*h].get(i).copied().unwrap_or(0) * n) % P
                })
            })
            .collect(),
        work,
    )
}
fn candidates(h: usize, d: usize, r: usize, g: &Vector) -> Vec<usize> {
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
    cols
}
fn main() {
    let g = vector();
    let f = [0, 1].map(|i| line_cover(&format!("row1408_{i}.tsv")));
    let mut cols = bank("j19first.log");
    cols.extend(bank("j19couple.log"));
    assert_eq!(cols.len(), 12);
    let mut count = 0;
    for (r, goal) in [2, 10].into_iter().enumerate().rev() {
        let mut options = candidates(1, 17 + 2 * r, r, &g);
        let mut seed = 1948377u64;
        let mut b = Frame::default();
        for j in 0..(2 * goal + 9) {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let x = options.swap_remove((seed >> 12) as usize % options.len());
            let (u, m) = eval(&f[0], x, &g, &cols);
            let (v, n) = eval(&f[1], x, &g, &cols);
            let t: Vec<_> = u.into_iter().zip(v).map(|(u, v)| [u, v]).collect();
            let mut flat = V::new();
            for (i, &[a, c]) in t.iter().enumerate() {
                inc(&mut flat, 2 * i, a);
                inc(&mut flat, 2 * i + 1, c);
            }
            if b.push(flat, x) {
                println!("cost {r} {m} {n}\nrow false {x} {t:?}");
                count += 1;
            }
            if b.0.len() == goal {
                break;
            }
        }
        println!("grade {r} kept {} of {goal} total {count}", b.0.len());
    }
    let mut q = Map::<usize, V>::new();
    for (i, (_, h, a)) in cols.iter().enumerate() {
        if *h == 0 {
            for (x, n) in c(&c(a, 31, &g, false), 15, &g, false) {
                if tags(x >> 32).len() > 1 {
                    continue;
                }
                inc(q.entry(x).or_default(), i, n)
            }
        }
    }
    let mut b = Frame::default();
    for (x, v) in q {
        if b.push(v.clone(), x) {
            let mut t = vec![[0, 0]; cols.len()];
            for (i, n) in v {
                t[i][0] = n;
            }
            println!("row true {x} {t:?}");
        }
    }
}
