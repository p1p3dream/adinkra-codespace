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
fn denominator(mut prefix: Vec<i8>, v: &[i8], sign: i64, o: &mut Vec<(W, i64)>) {
    if v.is_empty() {
        o.push((prefix.try_into().unwrap(), sign));
        return;
    }
    for j in 0..v.len() {
        let mut rest = v.to_vec();
        let x = rest.remove(j);
        for a in [1i8, -1] {
            prefix.push(x * a);
            denominator(
                prefix.clone(),
                &rest,
                sign * (a as i64) * if j % 2 == 0 { 1 } else { -1 },
                o,
            );
            prefix.pop();
        }
    }
}
fn main() {
    let t = "gd_hook_inputs";
    let mut chars = vec![Map::<W, i64>::new(); 10];
    chars[0].insert([0; 5], 1);
    for i in 0..32 {
        for j in (1..=9).rev() {
            let (u, v) = chars.split_at_mut(j);
            for (&w, &n) in &u[j - 1] {
                *v[0].entry(add(w, wt(i))).or_default() += n
            }
        }
    }
    let count = |c: W, d: usize, k: i8, l: i8| {
        let rho = [9, 7, 5, 3, 1];
        let mut a = vec![];
        denominator(vec![], &add(c, rho), 1, &mut a);
        assert_eq!(a.len(), 3840);
        let y = add([2 * k, 2 * l, 0, 0, 0], rho);
        a.into_iter()
            .map(|(x, n)| {
                n * chars[32 - d]
                    .get(&add(y, x.map(|v| -v)))
                    .copied()
                    .unwrap_or(0)
            })
            .sum::<i64>()
    };
    let verify = |v: &[X], h: usize, d: usize, k: i8, l: i8| {
        assert_eq!(count(HIGH[h], d, k, l), v.len() as i64);
        assert_eq!(probes(v).len(), v.len());
        for x in v {
            for j in 0..5 {
                let mut a = x.clone();
                for _ in 0..=if h == 0 {
                    [0, 0, 0, 0, 3][j]
                } else {
                    [0, 1, 0, 0, 1][j]
                } {
                    a = act_word(&a, j)
                }
                assert!(a.is_empty());
            }
        }
        println!(
            "h{h} t{d} shape {k},{l} exact multiplicity {} strings pass",
            v.len()
        );
    };
    for (d, k, h) in [
        (25, 2, 1),
        (27, 3, 1),
        (27, 1, 1),
        (29, 0, 1),
        (29, 2, 1),
        (23, 2, 0),
        (25, 3, 0),
        (25, 1, 0),
        (27, 0, 0),
        (27, 2, 0),
        (27, 4, 0),
    ] {
        verify(&get(&format!("{t}/gdtail"), d, k, h), h, d, k as i8, 0);
    }
    for (l, n, b) in [(1, 12, 11), (2, 4, 5)] {
        let name = if l == 1 { "h" } else { "2-" };
        verify(
            &readshape(t, name, 1, 25 + 2 * l, 2, l as i8, n),
            1,
            25 + 2 * l,
            2,
            l as i8,
        );
        verify(
            &readshape(t, name, 0, 23 + 2 * l, 2, l as i8, b),
            0,
            23 + 2 * l,
            2,
            l as i8,
        );
    }
    for (d, k) in [
        (29, 1),
        (29, 3),
        (29, 5),
        (31, 0),
        (31, 2),
        (31, 4),
        (31, 6),
    ] {
        assert_eq!(count(HIGH[0], d, k, 0), 0)
    }
    assert_eq!(count(HIGH[1], 29, 4, 0), 0);
    println!("No missing top harmonic or later symmetric targets");
    for (l, d, n, r) in [(1i8, 27, 5, 2), (2, 29, 1, 1)] {
        let v: Vec<X> = std::fs::read_to_string(format!("{t}/gdextend/2{l}-0.txt"))
            .unwrap()
            .lines()
            .map(|s| lift(&parse(s)).1)
            .collect();
        verify(&v, 0, d, 2, l);
        assert_eq!(v.len(), n);
        let m: Vec<_> = if l == 1 {
            vec![2281701311usize, 2348810111]
        } else {
            vec![2415919103]
        };
        assert!(m.iter().all(|a| a >> 31 == 1 && (a >> 15) & 1 == 1));
        let mat: Vec<Vec<Int>> = m
            .iter()
            .map(|a| v.iter().map(|u| u.get(a).copied().unwrap_or(0)).collect())
            .collect();
        assert_eq!(rank(&mat), r);
        let mut alt = 0;
        for i in 0..=2 {
            let c = [0, 1, 2].map(|a| a);
            let mult = count([c[2 - i]; 5], d + 1 + i, 2, l);
            alt += if i % 2 == 0 { mult } else { -mult }
        }
        assert_eq!(n as i64 - alt, r as i64);
        println!("one-flip symbol exhausts Cartan rank {r}; incoming {alt}");
    }
}
