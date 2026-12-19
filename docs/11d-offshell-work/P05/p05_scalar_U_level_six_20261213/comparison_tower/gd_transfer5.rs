include!("gd_linear.rs");
fn read(file: &str) -> Vec<V> {
    std::fs::read_to_string(file)
        .unwrap()
        .lines()
        .map(|l| {
            l.split_whitespace()
                .map(|a| {
                    let (x, n) = a.split_once(':').unwrap();
                    (x.parse::<usize>().unwrap(), n.parse::<i64>().unwrap())
                })
                .collect()
        })
        .collect()
}
fn wedge(m: usize, i: usize) -> V {
    if m >> i & 1 == 1 {
        V::new()
    } else {
        V::from([(m | (1 << i), s(m & ((1 << i) - 1)))])
    }
}
fn omega(m: usize) -> V {
    let mut v = V::new();
    for i in 0..16 {
        for (u, c) in wedge(m, 31 - i) {
            ax(&mut v, &wedge(u, i), c * s(i & 21))
        }
    }
    v
}
fn dot(x: &V, v: &V) -> i64 {
    x.iter()
        .fold(0, |r, (i, n)| (r + v.get(i).copied().unwrap_or(0) * n) % P)
}
fn back(f: &Cover, t: usize, h: usize) -> V {
    let mut a = Map::new();
    for (&(i, j), v) in &f.terms {
        for (&w, &n) in v {
            if f.words[w].0 != h {
                continue;
            }
            for (m, c) in wedge(t, i) {
                ax(a.entry(w).or_default(), &wedge(m, j), c * n)
            }
        }
    }
    let mut z = V::new();
    let mut len = 0;
    for (w, v) in a {
        let mut x = v;
        for &j in f.words[w].1.iter().rev() {
            len += x.len();
            assert!(len < 15000000);
            x = apply(&x, |m| tr(m, j + 5, None))
        }
        ax(&mut z, &x, 1)
    }
    z
}
fn gamma(m: usize) -> V {
    let mut z = V::new();
    let mut t = m & 0x55555555;
    while t != 0 {
        let b = t & t.wrapping_neg();
        t ^= b;
        if m & (b << 1) == 0 {
            inc(&mut z, m ^ (3 * b), 1)
        }
    }
    z
}
fn cross(f: &Cover, g: &Vector, t: usize, h: usize) -> V {
    let mut a = Map::new();
    for (&(i, j), v) in &f.terms {
        let mut y = V::new();
        for &(r, b) in &g.mul[i] {
            if r >> 32 == 10 {
                for (m, c) in diff(t, (r & MASK).trailing_zeros() as usize, None) {
                    ax(&mut y, &wedge(m, j), b * c)
                }
            }
        }
        for &(r, b) in &g.mul[j] {
            if r >> 32 == 10 {
                for (m, c) in wedge(t, i) {
                    ax(
                        &mut y,
                        &diff(m, (r & MASK).trailing_zeros() as usize, None),
                        b * c,
                    )
                }
            }
        }
        for (&w, &n) in v {
            if f.words[w].0 == h {
                ax(a.entry(w).or_default(), &y, n)
            }
        }
    }
    let mut z = V::new();
    let mut len = 0;
    for (w, v) in a {
        let mut x = v;
        for &j in f.words[w].1.iter().rev() {
            len += x.len();
            assert!(len < 15000000);
            x = apply(&x, |m| tr(m, j + 5, None))
        }
        ax(&mut z, &x, 1)
    }
    z
}
fn load(file: &str) -> Vec<(usize, V)> {
    std::fs::read_to_string(file)
        .unwrap()
        .lines()
        .map(|s| {
            let mut it = s.split_whitespace();
            let n = it.next().unwrap().parse().unwrap();
            let mut a = V::new();
            for (i, x) in it.enumerate() {
                inc(&mut a, i, x.parse().unwrap());
            }
            (n, a)
        })
        .collect()
}
fn main() {
    let t = std::env::args().nth(1).unwrap();
    let f = cover();
    let g = vector();
    let x = read(&format!("{t}/gd13.top"));
    let mut y = read(&format!("{t}/gdqa2.txt"))
        .into_iter()
        .map(|v| apply(&apply(&v, omega), omega))
        .collect::<Vec<_>>();
    for p in x {
        let q = apply(&apply(&p, gamma), gamma);
        for i in [0, 6, 7, 8, 9] {
            assert!(apply(&q, |m| tr(m, i, None)).is_empty())
        }
        y.push(q)
    }
    let mut mat = Frame::default();
    let mut table = String::new();
    use std::fmt::Write;
    let mut rows = vec![];
    for l in std::fs::read_to_string("gd_qjoin.log")
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("k2 D "))
    {
        let m = l.split_whitespace().nth(2).unwrap().parse().unwrap();
        let v = back(&f, m, 1);
        let mut u = V::new();
        for (i, col) in y.iter().enumerate() {
            inc(&mut u, i, dot(&v, col))
        }
        writeln!(table, "quartic {m} {u:?}").unwrap();
        rows.push(u.clone());
        mat.push(u, m);
    }
    println!("pure ideal degree4 k2 rank {}", mat.0.len());
    let result = load(&format!("{t}/fr3_7.txt"));
    let mut cok = Frame::default();
    let mut relation = V::new();
    for (m, row) in &result {
        let (r, mut a) = cok.project(row.clone());
        if r.is_empty() {
            inc(&mut a, *m, -1);
            relation = a
        } else {
            cok.push(row.clone(), *m);
        }
    }
    assert_eq!(cok.0.len(), 17);
    assert!(!relation.is_empty());
    let mut z = V::new();
    for (&m, &n) in &relation {
        ax(&mut z, &cross(&f, &g, m, 1), n)
    }
    let mut u = V::new();
    for (i, col) in y.iter().enumerate() {
        inc(&mut u, i, dot(&z, col))
    }
    let q = mat.project(u.clone()).0;
    writeln!(table, "transfer {u:?}").unwrap();
    writeln!(table, "relation {relation:?}").unwrap();
    println!(
        "read {} support {} transfer remaining {q:?}",
        relation.len(),
        z.len()
    );
    let p = format!("{t}/gdtransport5.txt");
    assert!(!std::path::Path::new(&p).exists());
    std::fs::write(p, table).unwrap();
}
