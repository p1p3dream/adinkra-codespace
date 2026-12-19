include!("jscalar_model.rs");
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
fn signed(f: &Cover, file: &str) -> (Int, Map<(usize, usize), X>) {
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
    for l in std::fs::read_to_string(file).unwrap().lines() {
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
fn bank(path: &str) -> Vec<(usize, usize, V)> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter_map(|s| s.strip_prefix("vec "))
        .map(|s| {
            let a: Vec<i64> = s
                .split(|c: char| !c.is_ascii_digit() && c != '-')
                .filter(|s| !s.is_empty())
                .map(|x| x.parse().unwrap())
                .collect();
            (
                a[0] as usize,
                a[1] as usize,
                a[2..]
                    .chunks_exact(2)
                    .map(|x| (x[0] as usize, x[1]))
                    .collect(),
            )
        })
        .collect()
}
fn center(n: i64) -> i128 {
    let y = n.rem_euclid(P);
    (if y > P / 2 { y - P } else { y }) as i128
}
fn step(m: usize, j: usize, g: &Vector, trans: bool) -> X {
    let mut a = exacttr(&X::from([(m & MASK, 1)]), j, false)
        .into_iter()
        .map(|(x, y)| (x | (m & !MASK), y))
        .collect::<X>();
    let h = (m >> 32) - 1;
    if trans {
        for (i, t) in g.act[j - 5].iter().enumerate() {
            if let Some(&n) = t.get(&h) {
                addi(&mut a, (m & MASK) | ((i + 1) << 32), center(n))
            }
        }
    } else {
        for (&i, &n) in &g.act[j][h] {
            addi(&mut a, (m & MASK) | ((i + 1) << 32), center(n))
        }
    }
    a
}
fn act(v: &X, j: usize, g: &Vector, t: bool) -> X {
    let mut a = X::new();
    for (&m, &n) in v {
        lin(&mut a, &step(m, j, g, t), n)
    }
    a
}
fn entry(f: &Cover, raw: &Map<(usize, usize), X>, x: usize, g: &Vector, inps: &[X]) -> Vec<i128> {
    let mut a = Map::<Vec<usize>, X>::new();
    let mut cost = 0;
    for (&(i, j), r) in raw {
        if x >> i & 1 != 0 {
            continue;
        }
        let y = x | (1 << i);
        if y >> j & 1 != 0 {
            continue;
        }
        let b = (s(x & ((1 << i) - 1)) * s(y & ((1 << j) - 1))) as i128;
        for (&k, &n) in r {
            let (h, p) = &f.words[k];
            if *h == 1 {
                addi(a.entry(p.clone()).or_default(), y | (1 << j), b * n)
            }
        }
    }
    while let Some((mut w, v)) = a.pop_last() {
        cost += v.len();
        assert!(cost < 15000000);
        if let Some(j) = w.pop() {
            lin(a.entry(w).or_default(), &act(&v, j + 5, g, true), 1)
        } else {
            return inps
                .iter()
                .map(|c| {
                    v.iter()
                        .map(|(x, n)| n * c.get(x).copied().unwrap_or(0))
                        .sum::<Int>()
                })
                .collect();
        }
    }
    vec![0; inps.len()]
}
fn main() {
    let g = vector();
    let mut z = vec![];
    let mut b = Frame::default();
    for (i, (_, _, v)) in bank("j19couple.log").into_iter().take(3).enumerate() {
        let (d, y) = lift(&v);
        assert!(d % P as i128 != 0);
        assert!(b.push(v, i));
        println!(
            "col {i} den {d} len {} max {}",
            y.len(),
            y.values().map(|n| n.abs()).max().unwrap()
        );
        for j in 5..10 {
            assert!(act(&y, j, &g, false).is_empty())
        }
        z.push(y)
    }
    for i in 0..2 {
        let file = format!("row1408_{i}.tsv");
        let f = line_cover(&file);
        let (d, raw) = signed(&f, &file);
        for (r, l) in include_str!("j19jet.log")
            .lines()
            .filter(|s| s.starts_with("row false "))
            .take(5)
            .enumerate()
        {
            let x = l
                .split_whitespace()
                .nth(2)
                .unwrap()
                .parse::<usize>()
                .unwrap();
            assert_eq!((x & MASK).count_ones(), 19);
            let val = entry(&f, &raw, x, &g, &z);
            println!("anchor {i} row {x} scale {d} entries {val:?}");
            assert_eq!(val.iter().all(|&x| x == 0), r < 4);
        }
    }
}
