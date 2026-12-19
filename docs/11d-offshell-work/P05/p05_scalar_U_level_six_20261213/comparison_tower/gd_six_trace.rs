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
fn phi(g: &Vector, l: &V) -> Vec<V> {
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
    let mut z = vec![V::new(); 11];
    ax(&mut z[lo], l, 247);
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
        ax(&mut z[d], &u, (19 * a) * inv(k) % P);
        ax(&mut z[hi], &spin_trans(&spin[i], &u), -inv(k));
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
            if f.words[w].0 == 1 {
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
fn main() {
    let t = std::env::args().nth(1).unwrap();
    let g = vector();
    let l = parse(
        std::fs::read_to_string(format!("{t}/gd6/sixjet.txt"))
            .unwrap()
            .lines()
            .last()
            .unwrap(),
    );
    let spec = phi(&g, &l);
    println!(
        "sizes {:?}",
        spec.iter().map(|v| v.len()).collect::<Vec<_>>()
    );
    let f = cover();
    let mut trial = read(&format!("{t}/gd6/short.txt"))
        .into_iter()
        .map(|x| apply(&x, omega))
        .collect::<Vec<_>>();
    for v in read(&format!("{t}/gdqa4.txt")) {
        let mut y = apply(&v, gamma);
        for _ in 0..3 {
            y = apply(&y, omega)
        }
        trial.push(y);
    }
    for v in &trial {
        for j in [0, 6, 7, 8, 9] {
            assert!(apply(v, |m| tr(m, j, None)).is_empty())
        }
        assert!(v
            .keys()
            .all(|&m| ext(m) == [7, -3, -1, -1, -1] && m.count_ones() == 15))
    }
    let mut mat = Frame::default();
    let mut rows = vec![];
    for l in std::fs::read_to_string(format!("{t}/gdfdec5.txt"))
        .unwrap()
        .lines()
    {
        let (i, p) = l.split_once(' ').unwrap();
        let i = i.parse::<usize>().unwrap();
        let z = parse(p);
        let mut r = V::new();
        for (j, c) in trial.iter().enumerate() {
            inc(&mut r, j, dot(&z, c));
        }
        mat.push(r.clone(), i);
        rows.push(r);
    }
    println!("I5 base rank {}", mat.0.len());
    let mut y = V::new();
    for block in 0..11 {
        let mut spec1 = vec![V::new(); 11];
        spec1[block] = spec[block].clone();
        for sl in spec1[block]
            .clone()
            .into_iter()
            .collect::<Vec<_>>()
            .chunks(40)
        {
            spec1[block] = sl.iter().copied().collect();
            ax(&mut y, &joint(&f, &g, &spec1), 1);
        }
        println!("trace tag {} support {}", block + 1, y.len());
    }
    let mut r = V::new();
    for (j, c) in trial.iter().enumerate() {
        inc(&mut r, j, dot(&y, c));
    }
    let (res, _) = mat.project(r.clone());
    println!("contrast {res:?}");
    rows.push(r);
    let p = format!("{t}/gd6/trace.txt");
    assert!(!std::path::Path::new(&p).exists());
    std::fs::write(p, format!("{rows:?}")).unwrap()
}
