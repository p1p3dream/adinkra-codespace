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
    for k in std::env::args().skip(2) {
        let cols = read(&format!("{tmp}/gdfb{k}.txt"));
        let mut b = Frame::default();
        let mut s = String::new();
        use std::fmt::Write;
        let mut rows = Map::new();
        for (i, z) in cols.iter().enumerate() {
            for (&m, &n) in z {
                inc(rows.entry(m).or_default(), i, n)
            }
        }
        let mut list: Vec<_> = rows.into_iter().collect();
        list.sort_by_key(|(m, _)| m.wrapping_mul(0xc2b2ae3d27d4eb4f));
        for (m, row) in list {
            if b.push(row, m) {
                let z = back(&f, m, 1);
                let mut maskpairs = 0;
                let mut tau = Map::<Vec<usize>, usize>::new();
                for l in std::fs::read_to_string("gd_return.tsv").unwrap().lines() {
                    let v: Vec<_> = l
                        .split_whitespace()
                        .map(|c| c.parse::<i64>().unwrap())
                        .collect();
                    if v[0] != 0 {
                        continue;
                    }
                    let pair = v[1] as usize;
                    let t: Vec<_> = v[3..].iter().map(|&n| n as usize).collect();
                    let n = z.keys().filter(|&&x| x & pair == pair).count();
                    maskpairs += n;
                    *tau.entry(t).or_default() += n;
                }
                println!(
                    "k{k} {m} support {} incidence {maskpairs} max {}",
                    z.len(),
                    tau.values().max().unwrap()
                );
                write!(s, "{m}").unwrap();
                for (i, c) in z {
                    write!(s, " {i}:{c}").unwrap()
                }
                writeln!(s).unwrap();
                if b.0.len() == cols.len() {
                    break;
                }
            }
        }
        assert_eq!(b.0.len(), cols.len());
        let p = format!("{tmp}/gdfdec{k}.txt");
        assert!(!std::path::Path::new(&p).exists());
        std::fs::write(p, s).unwrap()
    }
}
