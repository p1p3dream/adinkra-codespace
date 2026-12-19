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
fn combination(b: &[X], co: &[Int]) -> X {
    let mut y = X::new();
    assert_eq!(b.len(), co.len());
    for (x, &n) in b.iter().zip(co) {
        lin(&mut y, x, n)
    }
    y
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
fn letters(g: &Vector, m: usize, i: usize, a: usize) -> Option<(usize, Int)> {
    let (bit, n) = if a == 0 {
        (1 << i, 1)
    } else {
        let &(r, b) = g.mul[i].iter().find(|&&(r, _)| r >> 32 == a)?;
        (r & MASK, b as Int)
    };
    if (m & bit == 0) != (a != 0) {
        return None;
    }
    Some((
        m ^ bit,
        if (m & (bit - 1)).count_ones() & 1 == 0 {
            n
        } else {
            -n
        },
    ))
}
struct Ops {
    g: Vector,
    f: Cover,
    raw: Map<(usize, usize), X>,
}
impl Ops {
    // Each request: result index, number of F0 lowerings on the input, exterior operator tags in left/right order, coefficient.
    fn eval(&self, x: &X, k: i8, l: i8, req: &[(usize, usize, usize, usize, Int)]) -> Vec<X> {
        certify(x, k, l);
        let ord = req.iter().map(|r| r.1).max().unwrap();
        let mut starts = vec![x.clone()];
        for r in 0..ord {
            starts.push(act_word(&starts[r], 5))
        }
        let mut bank = Map::from([(vec![], starts)]);
        let mut out = vec![X::new(); req.iter().map(|r| r.0).max().unwrap() + 1];
        let mut visits = 0;
        for (&(i, j), row) in &self.raw {
            let mut a = vec![X::new(); ord + 1];
            for (&idx, &n) in row {
                let (h, word) = &self.f.words[idx];
                if *h == 0 {
                    continue;
                }
                for m in 1..=word.len() {
                    if bank.contains_key(&word[..m]) {
                        continue;
                    }
                    let e = word[m - 1];
                    let last = &bank[&word[..m - 1]];
                    let mut next = vec![];
                    for b in 0..=ord {
                        let mut p = act_word(&last[b], e);
                        visits += last[b].len();
                        assert!(visits < 15000000);
                        if b > 0 && e == 0 {
                            lin(
                                &mut p,
                                &last[b - 1],
                                -(b as Int) * (Int::from(k - l) + 1 - b as Int),
                            );
                        }
                        next.push(p);
                    }
                    bank.insert(word[..m].to_vec(), next);
                }
                for b in 0..=ord {
                    lin(&mut a[b], &bank[word][b], n)
                }
            }
            for &(r, b, si, sj, coef) in req {
                for (&m, &c) in &a[b] {
                    if let Some((v, d)) = letters(&self.g, m, j, sj) {
                        if let Some((u, e)) = letters(&self.g, v, i, si) {
                            addi(&mut out[r], u, c * d * e * coef)
                        }
                    }
                }
            }
        }
        println!(
            "forward {k},{l} words {} visits {visits} nnz {:?}",
            bank.len(),
            out.iter().map(|v| v.len()).collect::<Vec<_>>()
        );
        out
    }
}
fn sep(x: &X) -> Int {
    [(520093679, -9), (788529119, -2), (1039134719, -6)]
        .iter()
        .map(|(m, c)| x.get(m).copied().unwrap_or(0) * c)
        .sum()
}
fn main() {
    let t = std::env::args().nth(1).unwrap();
    let d = format!("{t}/gdtail");
    let f = cover();
    let (scale, raw) = signed(&f);
    assert_eq!(scale, 10);
    let op = Ops {
        f,
        g: vector(),
        raw,
    };
    let x = combination(&get(&d, 25, 2, 1), &[-76, -1, 0, -1, 0, -14]);
    assert!(!x.is_empty());
    let a = combination(&get(&d, 27, 3, 1), &[-48, -4, 4]);
    let mut lhs = op.eval(
        &x,
        2,
        0,
        &[
            (0, 0, 0, 0, 1),
            (1, 0, 0, 10, 1),
            (1, 0, 10, 0, 1),
            (2, 0, 10, 10, 1),
            (3, 0, 0, 8, 2),
            (3, 0, 8, 0, 2),
            (3, 1, 0, 10, -1),
            (3, 1, 10, 0, -1),
            (4, 0, 8, 8, 2),
            (5, 1, 8, 10, -1),
            (5, 1, 10, 8, -1),
            (6, 2, 10, 10, 1),
        ],
    );
    let rhs = op.eval(
        &a,
        3,
        0,
        &[(0, 0, 0, 0, 1), (1, 0, 10, 0, 1), (1, 0, 0, 10, 1)],
    );
    assert!(lhs[0].is_empty());
    for b in 0..2 {
        lin(&mut lhs[b + 1], &rhs[b], 1);
        assert!(lhs[b + 1].is_empty())
    }
    println!("top polynomial passed; input {} masks", x.len());
    let hook = readshape(&t, "h", 1, 27, 2, 1, 12);
    let h = combination(
        &hook,
        &[0, 0, -6384, 6864, -11448, 236, 360, -552, -512, 32, -8, -36],
    );
    let hreq = [
        (0, 0, 0, 0, 1),
        (1, 0, 0, 8, 1),
        (1, 0, 8, 0, 1),
        (2, 1, 0, 10, -1),
        (2, 1, 10, 0, -1),
    ];
    let hv = op.eval(&h, 2, 1, &hreq);
    assert!(!lhs[3].is_empty());
    lin(&mut lhs[3], &hv[0], 1);
    assert!(lhs[3].is_empty());
    for x in &hook[..2] {
        let y = op.eval(x, 2, 1, &hreq);
        assert!(y[0].is_empty());
        assert_eq!(sep(&y[1]) + sep(&y[2]), 0);
    }
    let mut err = X::new();
    let pieces = [&lhs[4], &lhs[5], &lhs[6], &hv[1], &hv[2]];
    println!("22 twice error terms {:?}", pieces.map(sep));
    for z in pieces {
        lin(&mut err, z, 1)
    }
    let z = readshape(&t, "2-", 1, 29, 2, 2, 4);
    for c in z {
        let r = op.eval(&c, 2, 2, &[(0, 0, 0, 0, 1)]);
        assert_eq!(sep(&r[0]), 0)
    }
    let m = [268435454usize, 520093679, 771751919, 788529119, 1039134719];
    let e = m.map(|j| 3 * err.get(&j).copied().unwrap_or(0));
    println!(
        "six times error {e:?} three-mask dual on twice error {}",
        sep(&err)
    );
    assert_eq!(e, [-7661952, 4164480, -3029184, 6889536, -4893696]);
    assert_eq!(3 * sep(&err), -21897216);
    assert_ne!(sep(&lhs[5]), 0);
    assert_ne!(sep(&hv[1]), 0);
    println!("cross omission, first derivative sign, coefficient scale mutations detected");
}
