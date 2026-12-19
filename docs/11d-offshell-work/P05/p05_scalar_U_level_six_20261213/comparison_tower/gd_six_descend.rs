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
fn phi(g: &Vector, l: &V, h: i64, r: i64) -> Map<(usize, usize), V> {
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
            1 => (r + 8) * (2 * r + 9),
            2 => (2 * r + 16) * (2 * r + 11),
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
        metric.insert((d, e), k * inv(a * b) % P);
        let u = spin_trans(&spin[j], l);
        ax(
            z.entry((d, hi)).or_default(),
            &u,
            (if h == 1 {
                2 * r + 9
            } else if h == 3 {
                19
            } else {
                2 * (2 * r + 11)
            }) * a
                * inv(k)
                % P,
        );
        if h == 2 {
            ax(
                z.entry((d, e)).or_default(),
                l,
                -(2 * r + 11) * a * b * inv(k) % P,
            );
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
fn joint(src: usize, f: &Cover, g: &Vector, spec: &[V]) -> V {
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
            if f.words[w].0 == src {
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
fn quad(src: usize, f: &Cover, g: &Vector, tag: (usize, usize), l: &V) -> V {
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
            if f.words[w].0 == src {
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
fn get(x: &mut &[u8]) -> usize {
    let (a, b) = x.split_at(8);
    *x = b;
    usize::from_le_bytes(a.try_into().unwrap())
}
fn bank(t: &str, h: usize) -> Vec<V> {
    let bytes = std::fs::read(format!(
        "{t}/gdsteps_{}.bank",
        if h == 0 { "b" } else { "i" }
    ))
    .unwrap();
    let mut p = &bytes[..];
    assert_eq!(get(&mut p), 66);
    let mut a = vec![];
    let mut b = Frame::default();
    for _ in 0..get(&mut p) {
        let mut v = V::new();
        for _ in 0..get(&mut p) {
            let m = get(&mut p);
            for _ in 0..get(&mut p) {
                let x = get(&mut p);
                let n = get(&mut p) as i64;
                if m == 170 {
                    inc(&mut v, x, n)
                }
            }
        }
        if b.push(v.clone(), a.len()) {
            a.push(v)
        }
    }
    assert_eq!(a.len(), [5, 8][h]);
    a
}
type Probe = [V; 2];
fn action(g: &Vector, f: &Cover, src: usize, v: &Probe, step: usize, r: usize, trace: bool) -> V {
    let mut y = V::new();
    let a = r as i64;
    let d = if trace {
        inv((2 * a + 7) * (2 * a + 7 + 2 * step as i64))
    } else {
        1
    };
    for (which, l) in v.iter().enumerate() {
        if l.is_empty() || (which == 0 && (src == 1 || step == 2)) {
            continue;
        }
        let spec = if trace {
            phi(g, l, step as i64, a)
        } else {
            Map::from([((9, 9), l.clone())])
        };
        for (tag, b) in spec {
            if which == 0 {
                for &(w, e) in &g.mul[31] {
                    if (w >> 32) - 1 == tag.0 {
                        for (&m, &n) in &b {
                            ax(
                                &mut y,
                                &diff(m, (w & MASK).trailing_zeros() as usize, None),
                                n * e % P,
                            )
                        }
                    }
                }
            } else {
                for sl in b.into_iter().collect::<Vec<_>>().chunks(20) {
                    let z = sl.iter().copied().collect();
                    if step == 2 {
                        ax(&mut y, &quad(src, f, g, tag, &z), 1)
                    } else {
                        let mut q = vec![V::new(); 11];
                        q[tag.0] = z;
                        ax(&mut y, &joint(src, f, g, &q), 1)
                    }
                }
            }
        }
    }
    scale(&mut y, d);
    y
}
fn main() {
    let t = std::env::args().nth(1).unwrap();
    let f = cover();
    let g = vector();
    let l = parse(
        std::fs::read_to_string("gd_six_lower.log")
            .unwrap()
            .lines()
            .next()
            .unwrap()
            .split_once('{')
            .unwrap()
            .1,
    );
    let m = parse(
        std::fs::read_to_string(format!("{t}/gd6/top.txt"))
            .unwrap()
            .lines()
            .last()
            .unwrap(),
    );
    let mut low = vec![Probe::default(); 7];
    let mut top = low.clone();
    let mut report = String::new();
    use std::fmt::Write;
    let log = |name: &str, pre: &str, pos: usize| {
        std::fs::read_to_string(name)
            .unwrap()
            .lines()
            .filter(|a| a.starts_with(pre))
            .map(|s| {
                s.split_whitespace()
                    .nth(pos)
                    .unwrap()
                    .parse::<usize>()
                    .unwrap()
            })
            .collect::<Vec<_>>()
    };
    let mut assign = |r: usize, w: usize, a: usize, b: Vec<usize>, is_low: bool| {
        for (i, x) in b.into_iter().enumerate() {
            let (row, c) = if is_low {
                (&mut low[r][w], l.get(&(a + i)).copied().unwrap_or(0))
            } else {
                (&mut top[r][w], -m.get(&(a + i)).copied().unwrap_or(0))
            };
            inc(
                row,
                if w == 0 && x >> 31 == 1 {
                    x ^ (1 << 31)
                } else {
                    x
                },
                c,
            )
        }
    };
    assign(3, 0, 57, vec![2147967259], true);
    assign(3, 1, 58, vec![50602087, 75571495], true);
    assign(4, 0, 0, log("gd_qjoin.log", "k2 G ", 2), true);
    assign(4, 0, 60, vec![996186], true);
    assign(4, 1, 7, log("gd_qjoin.log", "k2 D ", 2), true);
    assign(
        5,
        1,
        38,
        load(&format!("{t}/fr3_7.txt"))
            .iter()
            .map(|(m, _)| *m)
            .collect(),
        true,
    );
    assign(4, 0, 23, log("gd_qjoin.log", "k4 G ", 2), false);
    assign(4, 1, 0, log("gd_qjoin.log", "k4 D ", 2), false);
    assign(
        5,
        1,
        12,
        load(&format!("{t}/fr5_7.txt"))
            .iter()
            .map(|(m, _)| *m)
            .collect(),
        false,
    );
    let mut scalar: Vec<_> = (0..2).map(|h| low5(h)).collect();
    for j in [3usize, 2, 1, 0] {
        let vars = match j {
            3 => vec![
                read(&format!("{t}/gd_h3_30.txt")),
                read(&format!("{t}/gdshort3.txt"))
                    .iter()
                    .map(|x| apply(x, omega))
                    .collect(),
            ],
            2 => vec![bank(&t, 0), bank(&t, 1)],
            1 => (0..2).map(|h| low_fn(h, &g)).collect(),
            _ => scalar.clone(),
        };
        let mut transfer = V::new();
        let mut cols = vec![];
        for (h, v) in vars.iter().enumerate() {
            let mut y = V::new();
            for step in 1..=2 {
                ax(
                    &mut y,
                    &action(&g, &f, h, &top[j + step], step, j, false),
                    1,
                );
                ax(&mut y, &action(&g, &f, h, &low[j + step], step, j, true), 1);
            }
            for x in v {
                inc(&mut transfer, cols.len(), dot(&y, x));
                cols.push((h, x));
            }
        }
        let (rel, rows) = resolve(&f, &cols, &transfer, [0, 3, 6, 12][j], j, &mut report);
        if j == 0 {
            println!("actual leading modular contrast {transfer:?}");
            break;
        }
        if rows == 0 {
            break;
        }
        top[j] = rel;
        if j == 2 {
            let sc: Vec<_> = scalar
                .iter()
                .map(|v| apply(&apply(&v[0], omega), omega))
                .collect();
            let mut trc = V::new();
            for (h, x) in sc.iter().enumerate() {
                let mut z = action(&g, &f, h, &low[3], 1, 0, false);
                ax(&mut z, &action(&g, &f, h, &low[4], 2, 0, false), 1);
                inc(&mut trc, h, dot(&z, x));
            }
            let (v, n) = resolve(&f, &[(0, &sc[0]), (1, &sc[1])], &trc, 2, 20, &mut report);
            assert_eq!(n, 2);
            low[2] = v;
        }
    }
    let path = format!("{t}/gd6/desc.txt");
    assert!(!std::path::Path::new(&path).exists());
    std::fs::write(path, report).unwrap()
}
fn low5(h: usize) -> Vec<V> {
    low(h, 5, None)
}
fn low_fn(h: usize, g: &Vector) -> Vec<V> {
    low(h, 7, Some(g))
        .iter()
        .map(|v| {
            v.iter()
                .filter(|(m, _)| **m >> 32 == 10)
                .map(|(&m, &n)| (m & MASK, n))
                .collect()
        })
        .collect()
}
fn resolve(
    f: &Cover,
    cols: &[(usize, &V)],
    t: &V,
    need: usize,
    j: usize,
    report: &mut String,
) -> (Probe, usize) {
    use std::fmt::Write;
    let mut probes = Map::<usize, V>::new();
    if need > 0 {
        for (i, &(h, v)) in cols.iter().enumerate() {
            for (m, n) in emit(f, h, v, None, None) {
                inc(probes.entry(m).or_default(), i, n)
            }
        }
    }
    let mut base = Frame::default();
    let mut data = vec![];
    for (m, r) in probes.into_iter().rev() {
        if base.push(r.clone(), m) {
            data.push((m, r));
        }
    }
    let (res, b) = base.project(t.clone());
    println!(
        "degree {j} probes {} columns {} reduced {res:?}",
        base.0.len(),
        cols.len()
    );
    assert_eq!(base.0.len(), need);
    writeln!(report, "{j} {data:?} {t:?} {b:?}").unwrap();
    let mut p = Probe::default();
    if !res.is_empty() {
        return (p, 0);
    }
    for (m, n) in b {
        inc(&mut p[(m <= MASK) as usize], m & MASK, -n)
    }
    (p, need)
}
