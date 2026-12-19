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
type Mat = Vec<V>;
fn bracket(x: &Mat, y: &Mat) -> Mat {
    (0..x.len())
        .map(|i| {
            let mut z = apply(&y[i], |u| x[u].clone());
            ax(&mut z, &apply(&x[i], |u| y[u].clone()), -1);
            z
        })
        .collect()
}
fn moves(mut x: Mat, rest: Vec<Mat>) -> Vec<Mat> {
    let mut a = vec![x.clone()];
    for j in [1, 2, 3, 4, 4, 3, 2, 1] {
        x = bracket(&rest[j], &x);
        a.push(x.clone())
    }
    a
}
fn spin_trans(x: &Mat, v: &V) -> V {
    let mut z = V::new();
    for (j, col) in x.iter().enumerate() {
        for (&i, &n) in col {
            for (&m, &c) in v {
                if m >> i & 1 == 0 || m >> j & 1 != 0 {
                    continue;
                }
                let y = m ^ (1 << i);
                inc(
                    &mut z,
                    y | (1 << j),
                    c * n % P * s(m & ((1 << i) - 1)) * s(y & ((1 << j) - 1)),
                );
            }
        }
    }
    z
}
fn phi(g: &Vector, l: &V, h: i64) -> Map<(usize, usize), V> {
    let b: Vec<Mat> = (5..10)
        .map(|j| {
            (0..11)
                .map(|i| {
                    let mut r = V::new();
                    for k in 0..11 {
                        inc(&mut r, k, -g.act[j][k].get(&i).copied().unwrap_or(0))
                    }
                    r
                })
                .collect()
        })
        .collect();
    let c: Vec<Mat> = (5..10)
        .map(|j| {
            (0..32)
                .map(|i| letter(i, j).map_or_else(V::new, |x| V::from([(x, 1)])))
                .collect()
        })
        .collect();
    let n = moves(b[0].clone(), b);
    let spin = moves(c[0].clone(), c);
    let hi = 9;
    let lo = g.weight.iter().position(|&w| w == [2, 0, 0, 0, 0]).unwrap();
    assert_eq!(g.weight[hi], [-2, 0, 0, 0, 0]);
    let mut z = Map::new();
    ax(
        z.entry((lo, hi)).or_default(),
        l,
        match h {
            1 => 204,
            2 => 456,
            3 => 247,
            _ => unreachable!(),
        },
    );
    let mut metric = Map::new();
    for i in 0..9 {
        let j = 8 - i;
        let (&d, &a) = n[i][hi].first_key_value().unwrap();
        let (&e, &b) = n[j][hi].first_key_value().unwrap();
        let k = -n[i][e][&lo] * b;
        assert_eq!(k, -n[j][d][&lo] * a);
        assert_ne!(k, 0);
        for m in 0..11 {
            if m != hi && m != e {
                assert!(n[i][m].is_empty());
            }
        }
        println!("direction {i} tag {} factor {a} metric {k}", d + 1);
        metric.insert((d, e), k * inv(a * b) % P);
        let u = spin_trans(&spin[j], l);
        ax(
            z.entry((d, hi)).or_default(),
            &u,
            (if h == 1 {
                17
            } else if h == 3 {
                19
            } else {
                38
            }) * a
                * inv(k)
                % P,
        );
        if h == 2 {
            ax(z.entry((d, e)).or_default(), l, -19 * a * b * inv(k) % P);
        }
        ax(
            z.entry((hi, hi)).or_default(),
            &spin_trans(&spin[i], &u),
            -(if h == 3 { 1 } else { h }) * inv(k) % P,
        );
    }
    metric.insert((hi, lo), 1);
    metric.insert((lo, hi), 1);
    for f in &g.act {
        for i in 0..11 {
            for j in 0..11 {
                let mut q = 0;
                for (&k, &n) in &f[i] {
                    q = (q + n * metric.get(&(k, j)).copied().map_or(0, inv)) % P;
                }
                for (&k, &n) in &f[j] {
                    q = (q + n * metric.get(&(i, k)).copied().map_or(0, inv)) % P;
                }
                assert_eq!(q, 0);
            }
        }
    }
    z
}
fn joint(f: &Cover, g: &Vector, spec: &[V]) -> V {
    let mut a = Map::new();
    for (&(i, j), v) in &f.terms {
        let mut y = V::new();
        for &(r, b) in &g.mul[i] {
            for (&t, &n) in &spec[(r >> 32) - 1] {
                for (m, c) in diff(t, (r & MASK).trailing_zeros() as usize, None) {
                    ax(&mut y, &wedge(m, j), n * b * c)
                }
            }
        }
        for &(r, b) in &g.mul[j] {
            for (&t, &n) in &spec[(r >> 32) - 1] {
                for (m, c) in wedge(t, i) {
                    ax(
                        &mut y,
                        &diff(m, (r & MASK).trailing_zeros() as usize, None),
                        n * b * c,
                    )
                }
            }
        }
        for (&w, &n) in v {
            if f.words[w].0 == 0 {
                ax(a.entry(w).or_default(), &y, n)
            }
        }
    }
    let mut z = V::new();
    let mut len = 0;
    for (w, mut x) in a {
        for &j in f.words[w].1.iter().rev() {
            len += x.len();
            assert!(len < 15000000, "transpose bound");
            x = apply(&x, |m| tr(m, j + 5, None))
        }
        ax(&mut z, &x, 1)
    }
    z
}
fn quad(f: &Cover, g: &Vector, tag: (usize, usize), l: &V) -> V {
    let mut a = Map::new();
    for (&(i, j), v) in &f.terms {
        let mut y = V::new();
        for &(r, b) in &g.mul[i] {
            for &(p, e) in &g.mul[j] {
                let pair = ((r >> 32) - 1, (p >> 32) - 1);
                let n = (pair == tag) as i64 + (pair == (tag.1, tag.0)) as i64;
                if n == 0 {
                    continue;
                }
                for (&t, &q) in l {
                    for (m, c) in diff(t, (r & MASK).trailing_zeros() as usize, None) {
                        ax(
                            &mut y,
                            &diff(m, (p & MASK).trailing_zeros() as usize, None),
                            n * b * c * e * q % P * inv(2) % P,
                        );
                    }
                }
            }
        }
        for (&w, &n) in v {
            if f.words[w].0 == 0 {
                ax(a.entry(w).or_default(), &y, n)
            }
        }
    }
    let mut z = V::new();
    let mut len = 0;
    for (w, mut x) in a {
        for &j in f.words[w].1.iter().rev() {
            len += x.len();
            assert!(len < 15000000, "quad bound");
            x = apply(&x, |m| tr(m, j + 5, None))
        }
        ax(&mut z, &x, 1)
    }
    z
}
fn main() {
    let t = std::env::args().nth(1).unwrap();
    let g = vector();
    let f = cover();
    let a = parse(
        std::fs::read_to_string("gd_six_lower.log")
            .unwrap()
            .lines()
            .next()
            .unwrap()
            .split_once('{')
            .unwrap()
            .1,
    );
    let l = parse(
        std::fs::read_to_string(format!("{t}/gd6/sixjet.txt"))
            .unwrap()
            .lines()
            .last()
            .unwrap(),
    );
    let at = |j: &usize| a.get(j).copied().unwrap_or(0);
    let mut p = V::new();
    for (i, (m, _)) in load(&format!("{t}/fr3_7.txt")).iter().enumerate() {
        inc(&mut p, *m, at(&(i + 38)));
    }
    let mut g5 = V::new();
    let mut g6 = V::new();
    for (i, m) in std::fs::read_to_string("gd_fjoint.log")
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("G "))
        .enumerate()
    {
        inc(
            &mut g5,
            m.split_whitespace()
                .last()
                .unwrap()
                .parse::<usize>()
                .unwrap()
                ^ (1 << 31),
            at(&(15 + i)),
        )
    }
    for (i, m) in std::fs::read_to_string("gd_six_jet.log")
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("upper G "))
        .enumerate()
    {
        inc(
            &mut g6,
            m.split_whitespace()
                .last()
                .unwrap()
                .parse::<usize>()
                .unwrap()
                ^ (1 << 31),
            at(&(25 + i)),
        )
    }
    let prior = std::fs::read_to_string(format!("{t}/gd6/four.txt")).unwrap();
    let mut rows: Vec<_> = prior
        .split('{')
        .skip(1)
        .map(|v| parse(v.split_once('}').unwrap().0))
        .collect();
    assert_eq!(rows.len(), 26);
    let mut last = rows.pop().unwrap();
    rows.truncate(23);
    let b = read(&format!("{t}/gdqs43.txt"));
    let c = read(&format!("{t}/gd6/b5.txt"));
    let push = |r: &mut V, v: &V, col: &[V], offset: usize| {
        for (j, w) in col.iter().enumerate() {
            inc(r, offset + j, dot(v, w));
        }
    };
    let mut dp = 0;
    for line in std::fs::read_to_string("gd_qjoin.log")
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("k4 ") && l.contains("pivot"))
    {
        let i = line.split_whitespace().nth(2).unwrap().parse().unwrap();
        if line.starts_with("k4 D ") {
            push(&mut rows[dp], &back(&f, i, 0), &b, 60);
            dp += 1;
        } else {
            let mut r = V::new();
            push(&mut r, &V::from([(i, 1)]), &b, 60);
            rows.push(r)
        }
    }
    assert_eq!(dp, 12);
    let mut z = Frame::default();
    for (i, r) in rows.iter().enumerate() {
        z.push(r.clone(), i);
    }
    println!("k4 with D5 rank {}", z.0.len());
    for (i, (m, _)) in load(&format!("{t}/fr5_7.txt")).iter().enumerate() {
        push(&mut rows[12 + i], &cross(&f, &g, *m, 0), &b, 60);
        push(&mut rows[12 + i], &back(&f, *m, 0), &c, 78);
    }
    let mut test = Frame::default();
    for m in c
        .iter()
        .flat_map(|v| v.keys().copied().filter(|x| x >> 31 == 1))
        .collect::<std::collections::BTreeSet<_>>()
    {
        let mut r = V::new();
        push(&mut r, &V::from([(m, 1)]), &c, 78);
        if !test.push(r.clone(), m) {
            continue;
        }
        let u = m ^ (1 << 31);
        if u & 2 != 0 {
            push(&mut r, &V::from([(u ^ 2, 2 * s(u & 1))]), &b, 60);
        }
        println!("G5 top {m}");
        rows.push(r);
    }
    assert_eq!(test.0.len(), 6);
    let mut mat = Frame::default();
    for (i, r) in rows.iter().enumerate() {
        assert!(mat.push(r.clone(), i));
    }
    println!("base rank {}", mat.0.len());
    for (h, q, n) in [
        (1, p, inv(15 * 17)),
        (2, l.clone(), -inv(15 * 19)),
        (3, l, -inv(17 * 19)),
    ] {
        let mut y = V::new();
        let spec = phi(&g, &q, h);
        for (tag, v) in spec {
            for slice in v.into_iter().collect::<Vec<_>>().chunks(24) {
                let x = slice.iter().copied().collect();
                if h != 2 {
                    let mut z = vec![V::new(); 11];
                    z[tag.0] = x;
                    ax(&mut y, &joint(&f, &g, &z), 1);
                } else {
                    ax(&mut y, &quad(&f, &g, tag, &x), 1);
                }
            }
        }
        scale(&mut y, n);
        if h == 3 {
            push(&mut last, &y, &c, 78)
        } else {
            push(&mut last, &y, &b, 60)
        }
    }
    for (h, q, n) in [(1, g5, inv(15 * 17)), (3, g6, inv(17 * 19))] {
        let mut y = V::new();
        let spec = phi(&g, &q, h);
        for &(w, e) in &g.mul[31] {
            let tag = ((w >> 32) - 1, 9);
            for (&m, &d) in &spec[&tag] {
                ax(
                    &mut y,
                    &diff(m, (w & MASK).trailing_zeros() as usize, None),
                    d * e % P,
                )
            }
        }
        scale(&mut y, n);
        if h == 3 {
            push(&mut last, &y, &c, 78)
        } else {
            push(&mut last, &y, &b, 60)
        }
    }
    let (rem, rel) = mat.project(last.clone());
    println!("residual {rem:?}");
    rows.push(last);
    let path = format!("{t}/gd6/top.txt");
    assert!(!std::path::Path::new(&path).exists());
    std::fs::write(path, format!("{rows:?}\n{rel:?}")).unwrap()
}
