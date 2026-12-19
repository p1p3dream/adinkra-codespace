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
fn rank(mut a: Vec<Vec<i64>>) -> (usize, i64) {
    let mut n = 0;
    let mut piv = 1;
    let l = a.len();
    for i in (0..a[0].len()).rev() {
        let Some(k) = (n..l).find(|&k| a[k][i] != 0) else {
            continue;
        };
        if k != n {
            a.swap(k, n);
            piv = -piv
        }
        piv = piv * a[n][i] % P;
        let v = inv(a[n][i]);
        for k in n + 1..l {
            let c = a[k][i] * v % P;
            for j in 0..=i {
                a[k][j] = (a[k][j] - c * a[n][j] % P) % P
            }
        }
        n += 1;
    }
    (n, piv.rem_euclid(P))
}
fn main() {
    let t = std::env::args().nth(1).unwrap();
    let table = std::fs::read_to_string(format!("{t}/gd6/sixjet.txt")).unwrap();
    let rows: Vec<_> = table
        .lines()
        .map(|l| parse(l.split_once('{').unwrap().1))
        .collect();
    assert_eq!(rows.len(), 58);
    let mut v = V::new();
    for (m, a) in load(&format!("{t}/gd6/fr4_7.txt")) {
        ax(&mut v, &a, rows[57].get(&m).copied().unwrap_or(0))
    }
    assert!(v.is_empty());
    for k in [2, 4, 6] {
        let q = load(&format!("{t}/gd6/fr{k}_7.txt"));
        let n = q.len();
        println!(
            "six k{k} {:?}",
            rank(
                q.iter()
                    .map(|(_, v)| (0..n).map(|i| v.get(&i).copied().unwrap_or(0)).collect())
                    .collect()
            )
        );
    }
    let mut reverse = Frame::default();
    for (i, r) in rows[..56].iter().enumerate() {
        assert!(reverse.push(r.clone(), i))
    }
    let mut a = reverse.coords(rows[56].clone());
    inc(&mut a, 56, -1);
    println!("last relation {a:?}");
    let frame = |d: usize| read(&format!("{t}/gdfdec{d}.txt"));
    let mut l5 = V::new();
    let mut z = V::new();
    for (i, (m, _)) in load(&format!("{t}/fr3_7.txt")).iter().enumerate() {
        inc(&mut l5, *m, a.get(&(i + 38)).copied().unwrap_or(0));
    }
    let mut out = String::new();
    use std::fmt::Write;
    writeln!(out, "relation {a:?}").unwrap();
    writeln!(out, "L5 {l5:?}").unwrap();
    let f = cover();
    let g = vector();
    for (&m, &n) in &rows[57] {
        ax(&mut z, &cross(&f, &g, m, 1), -n)
    }
    let on5 = |v: &V| dot(&z, v);
    let mut x = V::new();
    for (&m, &n) in &l5 {
        ax(&mut x, &back(&f, m, 1), n)
    }
    ax(&mut x, &z, 1);
    println!("x span {} y1 span {}", x.len(), z.len());
    let mut cols = vec![];
    for v in read(&format!("{t}/gdqa4.txt")) {
        let mut y = v;
        for _ in 0..4 {
            y = apply(&y, omega)
        }
        cols.push(y);
    }
    for v in read(&format!("{t}/gdqa2.txt")) {
        let mut y = apply(&apply(&v, gamma), gamma);
        for _ in 0..4 {
            y = apply(&y, omega)
        }
        cols.push(y);
    }
    let mut v = V::new();
    for (&m, &n) in &rows[57] {
        ax(&mut v, &back(&f, m, 1), n);
    }
    println!(
        "I3 k4 extra {:?}",
        cols.iter().map(|c| dot(&v, c)).collect::<Vec<_>>()
    );
    let mut b = vec![];
    for p in read(&format!("{t}/gdshort3.txt")) {
        let mut y = p;
        while y.first_key_value().unwrap().0.count_ones() < 15 {
            y = apply(&y, omega)
        }
        b.push(y);
    }
    for p in read(&format!("{t}/gdqa2.txt")) {
        let mut y = apply(&p, gamma);
        for _ in 0..3 {
            y = apply(&y, omega)
        }
        b.push(y);
    }
    println!(
        "I3 k3 extra {:?}",
        b.iter().map(|c| (dot(&x, c), on5(c))).collect::<Vec<_>>()
    );
    let path = format!("{t}/gd6/sixrel.txt");
    assert!(!std::path::Path::new(&path).exists());
    std::fs::write(path, out).unwrap();
}
