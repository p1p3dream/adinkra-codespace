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
fn main() {
    let tmp = std::env::args().nth(1).unwrap();
    let f = cover();
    let a = read(&format!("{tmp}/gdfc3.txt"));
    let mut b = Frame::default();
    let mut rows = Map::new();
    for (i, v) in a.iter().enumerate() {
        for (&x, &n) in v {
            if x >> 31 == 1 {
                inc(rows.entry(x).or_default(), i, n)
            }
        }
    }
    for (x, r) in rows {
        if b.push(r, x) {
            println!("G {x}");
        }
    }
    assert_eq!(b.0.len(), 10);
    let mut out = String::new();
    use std::fmt::Write;
    let mut piv = 1;
    for l in std::fs::read_to_string(format!("{tmp}/fr3_7.txt"))
        .unwrap()
        .lines()
    {
        let mut it = l.split_whitespace();
        let m: usize = it.next().unwrap().parse().unwrap();
        let mut r = V::new();
        let v = back(&f, m, 0);
        write!(out, "{m}").unwrap();
        for (i, w) in a.iter().enumerate() {
            let c = dot(&v, w);
            inc(&mut r, i, c);
            write!(out, " {c}").unwrap()
        }
        writeln!(out).unwrap();
        for (i, x) in it.enumerate() {
            inc(&mut r, i + 20, x.parse().unwrap())
        }
        if let Some((&j, &n)) = b.project(r.clone()).0.first_key_value() {
            piv = piv * n % P;
            b.push(r, m);
            println!("D {m} slot {j}");
        } else {
            println!("dependent {m}")
        }
    }
    println!(
        "joint rank {} residual pivots {}",
        b.0.len(),
        piv.rem_euclid(P)
    );
    let path = format!("{tmp}/fc3read.txt");
    assert!(!std::path::Path::new(&path).exists());
    std::fs::write(path, out).unwrap();
}
