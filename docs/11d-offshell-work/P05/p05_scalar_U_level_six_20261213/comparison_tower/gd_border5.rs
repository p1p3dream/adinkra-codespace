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
fn parse(s: &str) -> V {
    let a = s
        .split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|x| !x.is_empty())
        .map(|c| c.parse::<i64>().unwrap())
        .collect::<Vec<_>>();
    a.chunks_exact(2).map(|x| (x[0] as usize, x[1])).collect()
}
fn main() {
    let t = std::env::args().nth(1).unwrap();
    let f = cover();
    let g = vector();
    let mut z = Frame::default();
    let b = read(&format!("{t}/gdmin.txt"));
    let c = read(&format!("{t}/gdfc3.txt"));
    let prev = std::fs::read_to_string(format!("{t}/gdtransport5.txt")).unwrap();
    let qrows: Map<usize, V> = prev
        .lines()
        .filter(|s| s.starts_with("quartic"))
        .map(|l| {
            (
                l.split_whitespace().nth(1).unwrap().parse().unwrap(),
                parse(l.split_once('{').unwrap().1),
            )
        })
        .collect();
    let mut table = String::new();
    use std::fmt::Write;
    for l in std::fs::read_to_string("gd_qjoin.log")
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("k2 ") && l.contains("pivot"))
    {
        let m = l
            .split_whitespace()
            .nth(2)
            .unwrap()
            .parse::<usize>()
            .unwrap();
        let mut u = V::new();
        if l.starts_with("k2 G") {
            for (i, v) in b.iter().enumerate() {
                inc(&mut u, i, v.get(&m).copied().unwrap_or(0))
            }
        } else {
            let y = back(&f, m, 0);
            for (i, v) in b.iter().enumerate() {
                inc(&mut u, i, dot(&y, v))
            }
            for (&i, &n) in &qrows[&m] {
                inc(&mut u, 11 + i, n)
            }
        }
        writeln!(table, "four {m} {u:?}").unwrap();
        assert!(z.push(u, m));
    }
    for l in std::fs::read_to_string("gd_fjoint.log")
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("G "))
    {
        let m = l
            .split_whitespace()
            .nth(1)
            .unwrap()
            .parse::<usize>()
            .unwrap();
        let mut u = V::new();
        let v = m ^ (1 << 31);
        if v & 2 != 0 {
            for (i, x) in b.iter().enumerate() {
                inc(
                    &mut u,
                    i,
                    2 * s(v & 1) * x.get(&(v ^ 2)).copied().unwrap_or(0),
                )
            }
        }
        for (i, x) in c.iter().enumerate() {
            inc(&mut u, i + 21, x.get(&m).copied().unwrap_or(0))
        }
        writeln!(table, "five {m} {u:?}").unwrap();
        assert!(z.push(u, m + 1));
    }
    let rel = parse(prev.lines().find(|x| x.starts_with("relation")).unwrap());
    assert_eq!(rel.len(), 18);
    let mut y = V::new();
    let mut e = V::new();
    for (&m, &n) in &rel {
        ax(&mut y, &cross(&f, &g, m, 0), n)
    }
    for (i, x) in b.iter().enumerate() {
        inc(&mut e, i, dot(&y, x))
    }
    for (i, n) in parse(prev.lines().find(|l| l.starts_with("transfer")).unwrap()) {
        inc(&mut e, i + 11, n)
    }
    for (m, x) in load(&format!("{t}/fc3read.txt")) {
        for (i, n) in x {
            inc(&mut e, i + 21, n * rel[&m])
        }
    }
    writeln!(table, "six 0 {e:?}").unwrap();
    let (r, a) = z.project(e);
    println!("basis {} remaining {r:?} functional {a:?}", z.0.len());
    let file = format!("{t}/gdbr5.txt");
    assert!(!std::path::Path::new(&file).exists());
    std::fs::write(file, table).unwrap()
}
