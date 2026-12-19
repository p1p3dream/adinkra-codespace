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
fn trans(g: &Vector, i: usize, r: usize, z: usize) -> Option<(usize, Int)> {
    let (a, c) = if z == 0 {
        (i, 1)
    } else {
        let mut it = g.mul[i].iter().filter(|(x, _)| x >> 32 == 10);
        let &(w, n) = it.next()?;
        assert!(it.next().is_none() && n.abs() == 2);
        ((w & MASK).trailing_zeros() as usize, n as Int)
    };
    if r >> a & 1 != z {
        return None;
    }
    Some((r ^ (1 << a), c * s(r & ((1 << a) - 1)) as Int))
}
fn action(g: &Vector, f: &Cover, raw: &Map<(usize, usize), X>, m: usize, d: usize) -> X {
    let mut a = Map::new();
    for (&(i, j), row) in raw {
        for h in 0..=1.min(d) {
            if d - h > 1 {
                continue;
            }
            if let Some((u, n)) = trans(g, i, m, h) {
                if let Some((x, b)) = trans(g, j, u, d - h) {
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
fn main() {
    let t = std::env::args().nth(1).unwrap();
    let f = cover();
    let g = vector();
    let (d, raw) = signed(&f);
    assert_eq!(d, 10);
    let b = read(&format!("{t}/gd6/b5.txt"))
        .iter()
        .map(|v| {
            apply(v, omega)
                .into_iter()
                .map(|(m, c)| (m, c as Int))
                .collect::<X>()
        })
        .collect::<Vec<_>>();
    let a = read(&format!("{t}/gd6/short.txt"))
        .iter()
        .map(|v| apply(&apply(&apply(v, omega), omega), omega))
        .collect::<Vec<_>>();
    assert_eq!(probes(&b).len(), 13);
    let mut adj = Frame::default();
    for (i, x) in a.iter().enumerate() {
        assert!(adj.push(x.clone(), i));
    }
    let mut rows = vec![];
    let mut out = String::new();
    use std::fmt::Write;
    for (j, inputs) in [
        probes(&b),
        probes(&get(&format!("{t}/gdtail"), 19, 6, 0)),
        probes(&get(&format!("{t}/gdtail"), 21, 7, 0)),
    ]
    .into_iter()
    .enumerate()
    {
        for m in inputs {
            let z = action(&g, &f, &raw, m, j);
            let mut v: Vec<Int> = a
                .iter()
                .map(|x| {
                    x.iter()
                        .map(|(i, n)| *n as Int * z.get(i).copied().unwrap_or(0))
                        .sum::<Int>()
                        .rem_euclid(P as Int)
                })
                .collect();
            if j == 0 {
                v.extend([0; 4])
            } else {
                let log = std::fs::read_to_string("gd_tail_exact.log").unwrap();
                let l = log
                    .lines()
                    .find(|l| l.contains(&format!(" {m} [")))
                    .unwrap();
                v.extend(
                    l.split_once('[')
                        .unwrap()
                        .1
                        .trim_end_matches(']')
                        .split(", ")
                        .map(|s| s.parse::<Int>().unwrap()),
                );
            }
            assert_eq!(v.len(), 21);
            writeln!(out, "{m} {v:?}").unwrap();
            rows.push(v)
        }
        println!(
            "stage {} rows {} modular rank {}",
            7 + j,
            rows.len(),
            rk(&rows)
        );
    }
    let name = format!("{t}/gdtail/seven.txt");
    assert!(!std::path::Path::new(&name).exists());
    std::fs::write(name, out).unwrap()
}
