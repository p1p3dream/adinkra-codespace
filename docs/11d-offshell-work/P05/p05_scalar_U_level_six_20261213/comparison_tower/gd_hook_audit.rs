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
fn readshape(t: &str, name: &str, h: usize, deg: usize, k: i8, l: i8, num: usize) -> Vec<X> {
    let mut w = HIGH[h].map(|i| -i);
    w[0] += 2 * k;
    w[1] += 2 * l;
    let b: Vec<_> = std::fs::read_to_string(format!("{t}/gdhook/{name}{h}.txt"))
        .unwrap()
        .lines()
        .map(|s| {
            let (_, z) = lift(&parse(s));
            assert!(z
                .keys()
                .all(|&m| ext(m) == w && m.count_ones() == deg as u32));
            for j in [0, 6, 7, 8, 9] {
                let mut v = exacttr(&z, j, false);
                if j == 6 {
                    for _ in 0..l {
                        v = exacttr(&v, j, false);
                    }
                }
                assert!(v.is_empty(), "{name}{h} {j}");
            }
            z
        })
        .collect();
    assert_eq!(probes(&b).len(), num);
    b
}
fn dot(z: &X, x: &X) -> Int {
    z.iter()
        .map(|(k, n)| n * x.get(k).copied().unwrap_or(0))
        .sum()
}
fn act_word(x: &X, j: usize) -> X {
    let mut y = X::new();
    for (&m, &n) in x {
        for i in 0..32 {
            if m & (1 << i) == 0 {
                continue;
            }
            if let Some(q) = letter(i, j) {
                if m & (1 << q) != 0 {
                    continue;
                }
                let r = m ^ (1 << i);
                let t = r | (1 << q);
                let parity =
                    ((m & ((1 << i) - 1)).count_ones() + (r & ((1 << q) - 1)).count_ones()) % 2;
                addi(&mut y, t, if parity == 1 { -n } else { n });
            }
        }
    }
    y
}
fn certify(x: &X, k: i8, l: i8) {
    for i in 0..5 {
        let mut y = x.clone();
        for _ in 0..=[0, 1, 0, 0, 1][i] {
            y = act_word(&y, i)
        }
        assert!(y.is_empty(), "E{i} on {k},{l}");
        let mut y = x.clone();
        for _ in 0..=[k - l, l, 0, 0, 0][i] {
            y = act_word(&y, i + 5)
        }
        assert!(y.is_empty(), "F{i} on {k},{l}");
    }
}
fn read(s: &str, prefix: &str) -> Vec<Vec<Int>> {
    s.lines()
        .filter(|l| l.starts_with(prefix))
        .map(|l| {
            l.split_once('[')
                .unwrap()
                .1
                .trim_end_matches(']')
                .split(", ")
                .map(|z| z.parse().unwrap())
                .collect()
        })
        .collect()
}
fn rank(v: &[Vec<Int>]) -> usize {
    let mut m = v.to_vec();
    let mut a = 0;
    for j in 0..v[0].len() {
        let Some(b) = (a..m.len()).find(|&i| m[i][j] != 0) else {
            continue;
        };
        m.swap(a, b);
        for i in (a + 1)..m.len() {
            let (x, y) = (m[a][j], m[i][j]);
            if y == 0 {
                continue;
            }
            let d = gcd(x.abs(), y.abs());
            for l in j..m[i].len() {
                m[i][l] = (x / d) * m[i][l] - (y / d) * m[a][l];
            }
            let g = m[i].iter().fold(0, |a, v| gcd(a, v.abs()));
            if g > 1 {
                m[i].iter_mut().for_each(|n| *n /= g)
            }
        }
        a += 1;
    }
    a
}
fn main() {
    let t = "gd_hook_inputs";
    let d = format!("{t}/gdtail");
    let rows = include_str!("gd_tail_exact.log");
    for (r, k, n, b) in [
        (10, 2, 6, 5),
        (11, 3, 3, 4),
        (11, 1, 3, 2),
        (12, 0, 1, 1),
        (12, 2, 2, 2),
        (12, 4, 0, 1),
    ] {
        let deg = 5 + 2 * r;
        let tgt = get(&d, deg - 2, k, 0);
        assert_eq!(probes(&tgt).len(), b);
        if n > 0 {
            let src = get(&d, deg, k, 1);
            assert_eq!(probes(&src).len(), n);
            for x in &src {
                certify(x, k as i8, 0)
            }
        }
        let z = read(rows, &format!("r{r} k{k} "));
        assert_eq!(z.len(), b);
        let masks: Vec<_> = rows
            .lines()
            .filter(|l| l.starts_with(&format!("r{r} k{k} ")))
            .map(|l| {
                l.split_whitespace()
                    .nth(2)
                    .unwrap()
                    .parse::<usize>()
                    .unwrap()
            })
            .collect();
        assert_eq!(masks, probes(&tgt));
        if (r, k) == (11, 1) || r == 12 && k != 4 {
            assert_eq!(rank(&z), b);
        } else {
            for a in &z {
                assert_eq!(
                    a.iter()
                        .zip([-76, -1, 0, -1, 0, -14, -48, -4, 4])
                        .map(|(x, y)| x * y)
                        .sum::<Int>(),
                    0
                );
            }
        }
        println!("{r} H{k} certified source {n} target {b}");
    }
    let h = readshape(t, "h", 1, 27, 2, 1, 12);
    for v in &h {
        certify(v, 2, 1)
    }
    let j = read(include_str!("gd_hook_jet.log"), "hook ");
    let sol = [
        0, 0, -6384, 6864, -11448, 236, 360, -552, -512, 32, -8, -36, 1,
    ];
    assert_eq!(j.len(), 11);
    for r in &j {
        assert_eq!(r.len(), 13);
        assert_eq!(&r[..2], &[0, 0]);
        assert_eq!(r.iter().zip(sol).map(|(a, b)| a * b).sum::<Int>(), 0);
    }
    let first: Vec<_> = j.iter().map(|r| r[..12].to_vec()).collect();
    assert_eq!(rank(&first), 10);
    let mut changed = first;
    for (r, b) in changed.iter_mut().zip(&j) {
        r.push(b[12])
    }
    changed[0][12] *= -1;
    assert_eq!(rank(&changed), 11);
    let z = readshape(t, "2-", 1, 29, 2, 2, 4);
    for v in &z {
        certify(v, 2, 2)
    }
    let a = read(include_str!("gd_hook_lift.log"), "shape 22 ");
    let mut m: Vec<_> = a.iter().map(|r| r[2..8].to_vec()).collect();
    assert_eq!(rank(&a), 5);
    assert_eq!(rank(&m), 4);
    let response = |i: usize| {
        a.iter()
            .zip([0, -9, 0, -2, -6])
            .map(|(r, c)| r[i] * c)
            .sum::<Int>()
    };
    for i in 0..8 {
        assert_eq!(response(i), 0)
    }
    assert_eq!(response(8), -21897216);
    for i in 0..5 {
        m[i].push(a[i][8]);
    }
    assert_eq!(rank(&m), 5);
    let mut damaged = m.clone();
    damaged[1][0] *= -1;
    assert_eq!(
        rank(&damaged.iter().map(|r| r[..6].to_vec()).collect::<Vec<_>>()),
        5
    );
    let mut dropped = m.clone();
    dropped.remove(1);
    assert_eq!(rank(&dropped), 4);
    assert_eq!(
        rank(&dropped.iter().map(|r| r[..6].to_vec()).collect::<Vec<_>>()),
        4
    );
    let g = vector();
    assert_eq!(g.act[5][7], V::from([(9, -1)]));
    assert!(g.act[5][9].is_empty());
    let mut e = V::new();
    let mut w = V::new();
    for i in 0..32 {
        for &(m, c) in &g.mul[i] {
            match m >> 32 {
                10 => {
                    e.insert(32 * i + (m & MASK).trailing_zeros() as usize, c);
                }
                8 => {
                    w.insert(32 * i + (m & MASK).trailing_zeros() as usize, c);
                }
                _ => {}
            }
        }
    }
    let lower = |x: &V| {
        let mut z = V::new();
        for (&n, &c) in x {
            if let Some(p) = letter(n / 32, 5) {
                inc(&mut z, p * 32 + n % 32, c)
            }
            if let Some(p) = letter(n % 32, 5) {
                inc(&mut z, n / 32 * 32 + p, c)
            }
        }
        z
    };
    assert_eq!(lower(&e), w);
    assert!(lower(&w).is_empty());
    println!("long root u -> w -> 0; hook rank 10/10, 22 rank 4/5; signed separator {}. Sign and row omission detected.",response(8));
}
