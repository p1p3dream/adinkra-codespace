include!("gd_linear.rs");
fn parse(s: &str) -> V {
    let a = s
        .split(|c: char| !c.is_ascii_digit() && c != '-')
        .filter(|x| !x.is_empty())
        .map(|c| c.parse::<i64>().unwrap())
        .collect::<Vec<_>>();
    a.chunks_exact(2).map(|x| (x[0] as usize, x[1])).collect()
}
fn rec(x: i64) -> (i64, i64) {
    let (mut a, mut b, mut c, mut d) = (P, 0, x.rem_euclid(P), 1);
    while c > 32767 {
        let q = a / c;
        (a, b, c, d) = (c, d, a - c * q, b - d * q);
    }
    if d < 0 {
        (-c, -d)
    } else {
        (c, d)
    }
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}
type Int = i128;
type X = Map<usize, Int>;
fn addi(a: &mut X, i: usize, c: Int) {
    let x = a.entry(i).or_default();
    *x += c;
    if *x == 0 {
        a.remove(&i);
    }
}
fn lin(a: &mut X, b: &X, c: Int) {
    for (&i, &n) in b {
        addi(a, i, c * n)
    }
}
fn lift(v: &V) -> (Int, X) {
    let mut d = 1;
    for &x in v.values() {
        let n = rec(x).1 as Int;
        d = d / gcd(d, n) * n;
    }
    let mut z = X::new();
    for (&i, &x) in v {
        let (a, b) = rec(x);
        let c = d / b as Int * a as Int;
        assert_eq!((c - d * x as Int) % P as Int, 0);
        addi(&mut z, i, c);
    }
    (d, z)
}
fn exacttr(v: &X, j: usize, cubic: bool) -> X {
    let mut a = X::new();
    for (&i, &n) in v {
        if cubic {
            for (x, b) in dual(i, j) {
                addi(&mut a, x, n * b as Int)
            }
        } else {
            let mut t = i;
            while t != 0 {
                let p = t.trailing_zeros() as usize;
                t &= t - 1;
                if let Some(q) = letter(p, j) {
                    if i >> q & 1 == 0 {
                        let count = (p.min(q) + 1..p.max(q))
                            .filter(|&r| i >> r & 1 == 1)
                            .count();
                        addi(
                            &mut a,
                            i ^ (1 << p) ^ (1 << q),
                            if count % 2 == 0 { n } else { -n },
                        );
                    }
                }
            }
        }
    }
    a
}
fn signed(f: &Cover) -> (Int, Map<(usize, usize), X>) {
    let cols: Vec<usize> = (0..32768)
        .filter(|&r| {
            let (a, b, c) = (r / 1024, r / 32 % 32, r % 32);
            a <= b && b <= c && add(add(wt(a), wt(b)), wt(c)) == HIGH[1]
        })
        .collect();
    let (bas, _) = sparse(&cols, |i, j| dual(i, j + 5));
    let (unit, z) = lift(&bas[0]);
    assert_eq!(unit, 1);
    for j in 5..10 {
        assert!(exacttr(&z, j, true).is_empty())
    }
    let lowest = [X::from([(key([31; 3]), 1)]), z];
    let mut raw = Map::new();
    for l in std::fs::read_to_string("row4224_1.tsv").unwrap().lines() {
        let a: Vec<_> = l
            .split_whitespace()
            .map(|s| s.parse::<i64>().unwrap())
            .collect();
        let mut letters = a[1..5].to_vec();
        letters.sort();
        for j in 0..4 {
            if j > 0 && letters[j] == letters[j - 1] {
                continue;
            }
            let mut p = letters.clone();
            let x = p.remove(j);
            addi(
                raw.entry((a[0] as usize, x as usize)).or_default(),
                key([p[0] as usize, p[1] as usize, p[2] as usize]),
                a[5] as Int,
            );
        }
    }
    let mut mult = 1;
    let mut out = Map::new();
    for (&k, v) in &f.terms {
        let (d, row) = lift(v);
        mult = mult / gcd(mult, d) * d;
        let mut residual = X::new();
        lin(&mut residual, &raw[&k], -d);
        for (&w, &a) in &row {
            let (h, word) = &f.words[w];
            let x = word
                .iter()
                .fold(lowest[*h].clone(), |x, &j| exacttr(&x, j, true));
            lin(&mut residual, &x, a);
        }
        assert!(residual.is_empty());
        out.insert(k, (d, row));
    }
    println!("ordered pairs {} common scale {mult}", out.len());
    (
        mult,
        out.into_iter()
            .map(|(k, (d, row))| {
                let mut y = X::new();
                lin(&mut y, &row, mult / d);
                (k, y)
            })
            .collect(),
    )
}
fn det(a: &[Vec<Int>]) -> Int {
    if a.is_empty() {
        return 1;
    }
    (0..a.len())
        .map(|i| {
            let mut b = a[1..].to_vec();
            for x in &mut b {
                x.remove(i);
            }
            a[0][i] * det(&b) * if i % 2 == 0 { 1 } else { -1 }
        })
        .sum()
}
fn get(t: &str, b: usize, k: usize, h: usize) -> Vec<X> {
    let rows = std::fs::read_to_string(format!("{t}/{b}-{k}-{h}.txt")).unwrap();
    let mut out = vec![];
    let mut w = HIGH[h].map(|x| -x);
    w[0] += 2 * k as i8;
    for l in rows.lines() {
        let (_, v) = lift(&parse(l));
        assert!(v
            .keys()
            .all(|&x| x.count_ones() as usize == b && ext(x) == w));
        for j in [0, 6, 7, 8, 9] {
            assert!(exacttr(&v, j, false).is_empty(), "nonintegral {b} {k} {h}")
        }
        out.push(v)
    }
    out
}
fn probes(x: &[X]) -> Vec<usize> {
    let mut base = Frame::default();
    let mut z = vec![];
    for m in x
        .iter()
        .flat_map(|v| v.keys().copied())
        .collect::<std::collections::BTreeSet<_>>()
    {
        let mut r = V::new();
        for (i, c) in x.iter().enumerate() {
            inc(
                &mut r,
                i,
                (c.get(&m).copied().unwrap_or(0) % P as Int) as i64,
            )
        }
        if base.push(r, m) {
            z.push(m)
        }
        if z.len() == x.len() {
            break;
        }
    }
    assert_eq!(z.len(), x.len());
    z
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
fn trans(g: &Vector, i: usize, r: usize, z: usize, tag: usize) -> Option<(usize, Int)> {
    let (a, c) = if z == 0 {
        (i, 1)
    } else {
        let mut it = g.mul[i].iter().filter(|(x, _)| x >> 32 == tag);
        let &(w, n) = it.next()?;
        assert!(it.next().is_none() && n.abs() <= 2);
        ((w & MASK).trailing_zeros() as usize, n as Int)
    };
    if r >> a & 1 != z {
        return None;
    }
    Some((r ^ (1 << a), c * s(r & ((1 << a) - 1)) as Int))
}
fn action(
    g: &Vector,
    f: &Cover,
    raw: &Map<(usize, usize), X>,
    m: usize,
    d: usize,
    tag: usize,
    tag2: usize,
) -> X {
    let mut a = Map::new();
    for (&(i, j), row) in raw {
        for h in 0..=1.min(d) {
            if d - h > 1 {
                continue;
            }
            if let Some((u, n)) = trans(g, i, m, h, tag) {
                if let Some((x, b)) = trans(g, j, u, d - h, if d == 1 { tag } else { tag2 }) {
                    for (&w, &c) in row {
                        if f.words[w].0 == 1 {
                            addi(a.entry(w).or_default(), x, b * n * c);
                        }
                    }
                }
            }
        }
    }
    let mut q = X::new();
    let mut cost = 0;
    for (w, mut v) in a {
        for &j in f.words[w].1.iter().rev() {
            cost += v.len();
            assert!(cost < 15000000);
            v = exacttr(&v, j + 5, false)
        }
        lin(&mut q, &v, 1)
    }
    q
}
fn rk(a: &[Vec<Int>]) -> usize {
    let mut b = Frame::default();
    for (m, r) in a.iter().enumerate() {
        let mut z = V::new();
        for (i, &n) in r.iter().enumerate() {
            inc(&mut z, i, (n % P as Int) as i64)
        }
        b.push(z, m);
    }
    b.0.len()
}
fn adj(sp: &Mat, x: &X) -> X {
    let mut y = X::new();
    for (j, col) in sp.iter().enumerate() {
        for (&i, &a) in col {
            assert!(a.abs() < 10);
            for (&m, &n) in x {
                if m >> i & 1 == 0 || m >> j & 1 != 0 {
                    continue;
                }
                let t = m ^ (1 << i);
                addi(
                    &mut y,
                    t | (1 << j),
                    n * a as Int * (s(m & ((1 << i) - 1)) * s(t & ((1 << j) - 1))) as Int,
                )
            }
        }
    }
    y
}
fn tags(m: usize, k: Int, h: usize, spin: &[Mat]) -> Map<(usize, usize), X> {
    let mut out = Map::new();
    let t = [8, 6, 4, 2, 1, 3, 5, 7, 9];
    let a = [1, 1, 1, 1, 2, 2, 2, 2, 2];
    let v = X::from([(m, 1)]);
    lin(
        out.entry((11, 10)).or_default(),
        &v,
        4 * if h == 1 {
            (k + 8) * (2 * k + 9)
        } else {
            (2 * k + 16) * (2 * k + 11)
        },
    );
    for i in 0..9 {
        let j = 8 - i;
        let n = if i % 2 == 0 { -2 } else { 2 };
        let w = adj(&spin[j], &v);
        lin(
            out.entry((t[i], 10)).or_default(),
            &w,
            n * a[i] * if h == 1 { 2 * k + 9 } else { 2 * (2 * k + 11) },
        );
        lin(
            out.entry((10, 10)).or_default(),
            &adj(&spin[i], &w),
            -n * h as Int,
        );
        if h == 2 {
            lin(
                out.entry((t[i], t[j])).or_default(),
                &v,
                -n * a[i] * a[j] * (2 * k + 11),
            );
        }
    }
    out
}
fn main() {
    let t = std::env::args().nth(1).unwrap();
    let f = cover();
    let g = vector();
    let (_, raw) = signed(&f);
    let c: Vec<Mat> = (5..10)
        .map(|j| {
            (0..32)
                .map(|i| letter(i, j).map_or_else(V::new, |x| V::from([(x, 1)])))
                .collect()
        })
        .collect();
    let sp = moves(c[0].clone(), c);
    assert_eq!(g.weight[10], [2, 0, 0, 0, 0]);
    let dir = format!("{t}/gdtail");
    for (r, k) in [(7, 7), (10, 4), (9, 5)] {
        let u = if r == 10 {
            std::fs::read_to_string(format!("{t}/gd10/h1.txt"))
                .unwrap()
                .lines()
                .map(|l| lift(&parse(l)).1)
                .collect()
        } else {
            get(&dir, 5 + 2 * r, k, 1)
        };
        let mut table = vec![];
        if r != 10 {
            for m in probes(&get(&dir, 3 + 2 * r, k, 0)) {
                let z = action(&g, &f, &raw, m, 0, 10, 10);
                let row: Vec<Int> = u
                    .iter()
                    .map(|v| {
                        v.iter()
                            .map(|(i, n)| n * z.get(i).copied().unwrap_or(0))
                            .sum()
                    })
                    .collect();
                println!("r{r} k{k} D0 {m} {row:?}");
                table.push(row);
            }
            println!("D0 mod rank {}", rk(&table));
        }
        if r == 9 {
            continue;
        }
        let log = std::fs::read_to_string("gd_tail_exact.log").unwrap();
        for h in 1..=2 {
            let den = 4 * (2 * k + 7) * (2 * k + 7 + 2 * h);
            for l in log
                .lines()
                .filter(|x| x.starts_with(&format!("r{} k{} ", r + h, k + h - 2)))
            {
                let m = l.split_whitespace().nth(2).unwrap().parse().unwrap();
                let mut y = X::new();
                for ((a, b), v) in tags(m, k as Int, h, &sp) {
                    for (q, n) in v {
                        let z = action(&g, &f, &raw, q, h, a, b);
                        if h == 1 {
                            lin(&mut y, &z, n)
                        } else {
                            assert_eq!(n % 2, 0);
                            lin(&mut y, &z, n / 2);
                            lin(&mut y, &action(&g, &f, &raw, q, h, b, a), n / 2);
                        }
                    }
                }
                let row: Vec<Int> = u
                    .iter()
                    .map(|v| {
                        v.iter()
                            .map(|(i, n)| n * y.get(i).copied().unwrap_or(0))
                            .sum()
                    })
                    .collect();
                println!("r{r} k{k} D{h} {m} /{den} {row:?}");
            }
        }
    }
}
