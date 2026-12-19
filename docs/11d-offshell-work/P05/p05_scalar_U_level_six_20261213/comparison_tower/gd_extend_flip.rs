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
    let s = std::env::args().nth(1).unwrap();
    for (t, k, l, dim, g_rank) in [(27, 2, 1, 5, 2), (29, 2, 2, 1, 1)] {
        let path = if l == 1 {
            format!("{s}/gdextend/21-0.txt")
        } else {
            format!("{s}/gdextend/22-0.txt")
        };
        let v: Vec<X> = std::fs::read_to_string(&path)
            .unwrap()
            .lines()
            .map(|s| lift(&parse(s)).1)
            .collect();
        assert_eq!(v.len(), dim);
        assert_eq!(probes(&v).len(), dim);
        for x in &v {
            assert!(x
                .keys()
                .all(|&m| m.count_ones() == t && ext(m) == [2 * k - 3, 2 * l - 3, -3, -3, -3]));
            for j in 0..5 {
                let mut a = x.clone();
                for _ in 0..=[0, 0, 0, 0, 3][j] {
                    a = act_word(&a, j);
                }
                assert!(a.is_empty());
                let mut a = x.clone();
                for _ in 0..=[k - l, l, 0, 0, 0][j] {
                    a = act_word(&a, j + 5);
                }
                assert!(a.is_empty());
            }
        }
        for i in [0, 15, 23, 27, 29, 30] {
            let mask = (1usize << 31) | if i == 0 { 0 } else { 1usize << i };
            let ms: std::collections::BTreeSet<_> = v
                .iter()
                .flat_map(|r| r.keys().copied())
                .filter(|m| m & mask == mask)
                .collect();
            let m: Vec<Vec<_>> = ms
                .iter()
                .map(|a| v.iter().map(|r| r.get(a).copied().unwrap_or(0)).collect())
                .collect();
            let r = if m.is_empty() { 0 } else { rank(&m) };
            println!(
                "theta{t} 2{l} bit31 plus {i} rank {r} count {} expected {g_rank}",
                ms.len()
            );
            if i == 15 || i == 0 {
                for (a, row) in ms.iter().zip(m).take(6) {
                    println!("mask {a} {row:?}")
                }
            }
        }
    }
}
