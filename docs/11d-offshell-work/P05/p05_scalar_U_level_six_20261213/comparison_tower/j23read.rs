include!("j23core.rs");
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
fn main() {
    let g = vector();
    let f = [0, 1].map(|i| line_cover(&format!("row1408_{i}.tsv")));
    let cols = bank("j23input.log");
    assert_eq!(cols.len(), 18);
    for s in include_str!("j23probe.log")
        .lines()
        .filter(|s| s.starts_with("probe "))
    {
        let x = s
            .split_whitespace()
            .last()
            .unwrap()
            .parse::<usize>()
            .unwrap();
        let (u, m) = eval(&f[0], x, &g, &cols);
        let (v, n) = eval(&f[1], x, &g, &cols);
        let t: Vec<_> = u.into_iter().zip(v).map(|(u, v)| [u, v]).collect();
        println!("cost {m} {n}\nrow false {x} {t:?}");
    }
    for &(r, h, ref v) in &cols {
        if h == 0 {
            let z = c(&c(v, 31, &g, false), 15, &g, false);
            println!("J {r} {}", z.len());
        }
    }
}
