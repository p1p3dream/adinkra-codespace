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
fn main() {
    let t = std::env::args().nth(1).unwrap();
    let f = cover();
    let (d, raw) = signed(&f);
    let cols: Vec<_> = std::fs::read_to_string(format!("{t}/h1.txt"))
        .unwrap()
        .lines()
        .map(|l| lift(&parse(l)))
        .collect();
    for (i, (m, v)) in cols.iter().enumerate() {
        assert!(v
            .keys()
            .all(|&a| a.count_ones() == 25 && ext(a) == [5, -3, -1, -1, -1]));
        for j in [0, 6, 7, 8, 9] {
            assert!(exacttr(v, j, false).is_empty())
        }
        println!("source {i} denom {m}, support {}", v.len());
    }
    let mut a = vec![];
    for l in std::fs::read_to_string("gd_ten_block.log")
        .unwrap()
        .lines()
        .filter(|x| x.starts_with("D "))
    {
        let m = l
            .split_whitespace()
            .nth(1)
            .unwrap()
            .parse::<usize>()
            .unwrap();
        let mut terms = Map::<usize, X>::new();
        for (&(i, j), row) in &raw {
            if i == j || m >> i & 1 != 0 || m >> j & 1 != 0 {
                continue;
            }
            let src = m | (1 << i) | (1 << j);
            let minus = ((0..j).filter(|&r| src >> r & 1 == 1).count()
                + (0..i).filter(|&r| m >> r & 1 == 1).count())
                % 2
                == 1;
            for (&w, &n) in row {
                if f.words[w].0 == 1 {
                    addi(terms.entry(w).or_default(), src, if minus { -n } else { n })
                }
            }
        }
        let mut func = X::new();
        for (w, v) in terms {
            let q = f.words[w]
                .1
                .iter()
                .rev()
                .fold(v, |q, &j| exacttr(&q, j + 5, false));
            lin(&mut func, &q, 1)
        }
        let r: Vec<Int> = cols
            .iter()
            .map(|(_, c)| {
                c.iter()
                    .map(|(k, n)| n * func.get(k).copied().unwrap_or(0))
                    .sum()
            })
            .collect();
        for (j, n) in l
            .split_once('[')
            .unwrap()
            .1
            .trim_end_matches(']')
            .split(", ")
            .enumerate()
        {
            assert_eq!(
                (r[j] - n.parse::<Int>().unwrap() * d * cols[j].0) % P as Int,
                0
            )
        }
        println!("{m} {r:?}");
        a.push(r);
    }
    assert_eq!(a.len(), 6);
    let mut den = 0;
    for row in &a {
        for &n in row {
            den = gcd(den, n.abs())
        }
    }
    println!("matrix content {den}");
    for r in &mut a {
        for n in r {
            *n /= den;
        }
    }
    let d = det(&a[..4]);
    assert_ne!(d, 0);
    println!("primitive first four determinant {d}");
    for j in 4..6 {
        let mut v = [0; 6];
        v[j] = d;
        for k in 0..4 {
            let mut u = a[..4].to_vec();
            u[k] = a[j].clone();
            v[k] = -det(&u);
        }
        let div = v.iter().fold(0, |k, x| gcd(k, x.abs()));
        for r in &mut v {
            *r /= div;
        }
        for c in 0..4 {
            assert_eq!((0..6).map(|i| v[i] * a[i][c]).sum::<Int>(), 0);
        }
        println!("left {v:?}");
    }
}
