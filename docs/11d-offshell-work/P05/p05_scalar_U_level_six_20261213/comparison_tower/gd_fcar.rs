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
fn parse(s: &str) -> V {
    let a = s
        .split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|x| !x.is_empty())
        .map(|c| c.parse::<i64>().unwrap())
        .collect::<Vec<_>>();
    a.chunks_exact(2).map(|x| (x[0] as usize, x[1])).collect()
}
fn main() {
    let tmp = std::env::args().nth(1).unwrap();
    let f = cover();
    let g = vector();
    let z = std::fs::read_to_string(format!("{tmp}/gdtransport5.txt")).unwrap();
    let l = parse(z.lines().last().unwrap());
    let z = std::fs::read_to_string(format!("{tmp}/gdbr5.txt")).unwrap();
    let recorded = parse(z.lines().last().unwrap().split_once('{').unwrap().1);
    let mut x = read(&format!("{tmp}/gdmin.txt"));
    let mut a = read(&format!("{tmp}/gdqa2.txt"))
        .into_iter()
        .map(|v| apply(&apply(&v, omega), omega))
        .collect::<Vec<_>>();
    for v in read(&format!("{tmp}/gd13.top")) {
        let w = apply(&apply(&v, gamma), gamma);
        a.push(w)
    }
    x.extend(a);
    for (h, v) in x.iter().enumerate() {
        let mut w = HIGH[if h < 11 { 0 } else { 1 }].map(|s| -s);
        w[0] += 4;
        assert!(v.keys().all(|&u| ext(u) == w && u.count_ones() == 13));
        for j in [0, 6, 7, 8, 9] {
            assert!(apply(v, |m| tr(m, j, None)).is_empty())
        }
    }
    let mut p = [None; 32];
    for i in 0..32 {
        for &(t, n) in &g.mul[i] {
            if t >> 32 == 10 {
                assert!(p[i]
                    .replace(((t & MASK).trailing_zeros() as usize, n))
                    .is_none());
            }
        }
    }
    assert_eq!(p[31], Some((1, 2)));
    assert_eq!(p.iter().flatten().count(), 16);
    let mut all = V::new();
    let mut b = V::new();
    let mut cycles = 0;
    for h in 0..2 {
        let mut rows = Map::<usize, V>::new();
        for (&(i, j), st) in &f.terms {
            let mut tr = V::new();
            for (index, con, a) in [(i, j, 1), (j, i, -1)] {
                if let Some((u, n)) = p[index] {
                    for (&m, &c) in &l {
                        if m >> u & 1 == 1 {
                            let r = m ^ (1 << u);
                            if r >> con & 1 == 0 {
                                inc(
                                    &mut tr,
                                    r | (1 << con),
                                    n * c * a * s(m & ((1 << u) - 1)) * s(r & ((1 << con) - 1)),
                                )
                            }
                        }
                    }
                }
            }
            if let Some((u, n)) = p[j] {
                if u == i {
                    ax(&mut tr, &l, n);
                    cycles += 1
                }
            }
            for (&k, &n) in st {
                if f.words[k].0 == h {
                    ax(rows.entry(k).or_default(), &tr, n)
                }
            }
        }
        let mut q = V::new();
        for (j, v) in rows {
            let d = f.words[j]
                .1
                .iter()
                .rev()
                .fold(v, |t, &j| apply(&t, |u| tr(u, 5 + j, None)));
            ax(&mut q, &d, 1);
        }
        for (i, v) in x.iter().enumerate() {
            if (i >= 11) as usize == h {
                inc(&mut all, i, dot(&q, v));
            }
        }
        println!("CAR {h} terms {} support {}", cycles, q.len());
    }
    for (&i, &n) in &recorded {
        if i < 21 {
            inc(&mut b, i, n)
        }
    }
    ax(&mut all, &b, -1);
    assert!(all.is_empty());
    println!("all 21 agree");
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
