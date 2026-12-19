use std::collections::BTreeMap as M;
type W = [i32; 4];
const P: i64 = 1000003;
fn inv(x: i64) -> i64 {
    let mut t = x;
    let mut y = 1;
    let mut n = P - 2;
    while n != 0 {
        if n % 2 != 0 {
            y = y * t % P;
        }
        n /= 2;
        t = t * t % P;
    }
    y
}
fn sg(m: u32) -> i64 {
    if m.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn sgn(m: u32, i: u32) -> i64 {
    sg(m % (1 << i))
}
fn op(i: u32, h: u32) -> (u32, i64) {
    if h == 8 {
        return (i, sg(i));
    }
    let j = h % 4;
    if (i >> j & 1 == 1) != (h >= 4) {
        return (i, 0);
    }
    (i ^ 1 << j, sgn(i, j))
}
fn wt(x: u32) -> W {
    std::array::from_fn(|i| if x >> i & 1 == 1 { 1 } else { -1 })
}
fn plus(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn axis(i: u32) -> W {
    std::array::from_fn(|j| {
        if j as u32 == i {
            2
        } else if j as u32 + 4 == i {
            -2
        } else {
            0
        }
    })
}
fn weight(m: u32, f: fn(u32) -> W) -> W {
    let mut x = m;
    let mut w = [0; 4];
    while x != 0 {
        let j = x.trailing_zeros();
        x &= x - 1;
        w = plus(w, f(j))
    }
    w
}
fn dom(w: W) -> bool {
    w[3] >= 0 && w.windows(2).all(|z| z[0] >= z[1])
}
fn dual(i: u32) -> u32 {
    if i == 8 {
        8
    } else {
        i ^ 4
    }
}
fn mu(i: u32) -> i64 {
    if i == 8 {
        1
    } else {
        2
    }
}

// Spin(9) split axes; Clifford algebra on the 16 spinor labels.
fn fw(m: u32) -> W {
    plus([0, 0, 0, -4], weight(m, |i| wt(15 - i)))
}
fn gam(a: u32, m: u32) -> (u32, i64) {
    let i = a.min(15 - a);
    if (m >> i & 1 == 1) != (a < 8) {
        return (m, 0);
    }
    (
        m ^ (1 << i),
        sgn(m, i) * if a >= 8 { 2 } else { sg(a & 10) },
    )
}
type Col = (u32, u32, u32);
type Row = Vec<(usize, i64)>;
#[derive(Clone)]
struct Elim {
    piv: Vec<Row>,
    rank: usize,
}
impl Elim {
    fn new(n: usize) -> Self {
        Self {
            piv: vec![vec![]; n],
            rank: 0,
        }
    }
    fn push(&mut self, row: &Row) {
        let n = self.piv.len();
        if self.rank == n || row.is_empty() {
            return;
        }
        let mut x = vec![0i64; n];
        for &(i, c) in row {
            x[i] += c
        }
        for i in 0..n {
            let a = x[i] % P;
            if a == 0 {
                continue;
            }
            if self.piv[i].is_empty() {
                let q = inv(a);
                self.piv[i] = (i..n)
                    .filter_map(|k| {
                        let y = (x[k] % P) * q % P;
                        if y == 0 {
                            None
                        } else {
                            Some((k, y))
                        }
                    })
                    .collect();
                self.rank += 1;
                return;
            }
            for &(k, c) in &self.piv[i] {
                x[k] -= c * a
            }
        }
    }
}

fn root(i: u32) -> W {
    plus(axis(i), axis(if i == 3 { 8 } else { i + 5 }))
}
fn rs(i: u32, t: u32) -> (u32, i64) {
    let (v, c) = op(t, if i == 3 { 8 } else { i + 5 });
    let (u, d) = op(v, i);
    (u, c * d)
}
fn rv(i: u32, m: u32) -> Vec<(u32, i64)> {
    let mut v = vec![];
    for (a, b, c) in [
        (
            if i == 3 { 8 } else { i + 1 },
            i,
            if i == 3 { 2 } else { 1 },
        ),
        (4 + i, if i == 3 { 8 } else { 5 + i }, -1),
    ] {
        if m >> a & 1 == 1 && m >> b & 1 == 0 {
            let w = m ^ (1 << a);
            v.push((w | (1 << b), c * sgn(m, a) * sgn(w, b)))
        }
    }
    v
}
fn rf(i: u32, m: u32) -> M<u32, i64> {
    let mut v = M::new();
    for s in 0..16 {
        let (a, b) = rs(i, s);
        let (l, c) = gam(15 - s, m);
        let (h, d) = gam(a, l);
        *v.entry(h).or_default() += sg(s & 10) * b * c * d;
    }
    v.retain(|_, c| *c != 0);
    v // Four times the spin lift.
}
fn comm() {
    for i in 0..4 {
        for t in 0..16 {
            for m in 0..256 {
                let mut r = M::new();
                let (a, b) = gam(t, m);
                for (j, c) in rf(i, a) {
                    *r.entry(j).or_insert(0) += c * b
                }
                for (j, c) in rf(i, m) {
                    let (u, v) = gam(t, j);
                    *r.entry(u).or_insert(0) -= v * c
                }
                let (s, c) = rs(i, t);
                let (u, d) = gam(s, m);
                *r.entry(u).or_insert(0) -= 4 * c * d;
                assert!(r.values().all(|&x| x == 0));
            }
        }
    }
}
fn dim(w: W) -> usize {
    let mut n = 1i128;
    let mut d = 1i128;
    for i in 0..4 {
        let b = 7 - 2 * i as i128;
        let a = b + w[i] as i128;
        n *= a;
        d *= b;
        for j in 0..i {
            let x = 7 - 2 * j as i128;
            let y = x + w[j] as i128;
            n *= y * y - a * a;
            d *= x * x - b * b;
        }
    }
    assert_eq!(n % d, 0);
    (n / d) as usize
}
// A channel's lowest vector, given as (cost, form, blade). The form
// labels the top source, the blade is embedded in the spinor pair.
fn low(k: u32, j: usize) -> Vec<(i64, u32, u32)> {
    let neg = |r: usize| ((1 << r) - 1) << 4;
    if k == 4 {
        return vec![(1, 240, neg(j))];
    }
    if j >= 4 {
        return vec![(1, 16, neg(j - 3))];
    }
    let v = neg(j + 1);
    (4..5 + j as u32)
        .map(|i| (sgn(v, i), 1 << i, v ^ (1 << i)))
        .collect()
}
type Small = [M<u32, Row>; 8];
fn single(k: u32) -> M<W, (usize, Small)> {
    let mut cols: M<W, M<Col, usize>> = M::new();
    for a in 0..256 {
        for i in 0u32..512 {
            if i.count_ones() != k {
                continue;
            }
            for t in 0..16 {
                let w = plus(fw(a), plus(weight(i, |b| axis(dual(b))), wt(15 - t)));
                if dom(w) {
                    let c = cols.entry(w).or_default();
                    c.insert((i, t, a), c.len());
                }
            }
        }
    }
    let mut out = M::new();
    for (&w, c) in &cols {
        let n = c.len();
        let mut e = Elim::new(n);
        let mut check = vec![];
        let mut eq: M<(u32, u32, u32), Row> = M::new();
        for (&(v, t, a), &h) in c {
            for i in 0..9 {
                if v >> i & 1 == 0 {
                    continue;
                }
                let (u, d) = op(t, i);
                if d != 0 {
                    // gamma_dual(i) on the lower form takes u to t.
                    let (s, b) = op(u, dual(i));
                    assert_ne!(b, 0);
                    assert_eq!(s, t);
                    eq.entry((v ^ (1 << i), u, a))
                        .or_default()
                        .push((h, b * sgn(v, i) * mu(i)))
                }
            }
        }
        for row in eq.values() {
            e.push(row);
            check.push(row.clone())
        }
        let trace = e.rank;
        for i in 0..4 {
            eq.clear();
            for (&(v, t, a), &h) in c {
                for (b, d) in rf(i, a) {
                    assert_eq!(fw(b), plus(fw(a), root(i)));
                    eq.entry((v, t, b)).or_default().push((h, d))
                }

                for l in 0..9 {
                    if v >> l & 1 == 0 {
                        continue;
                    }
                    let b = if l == i {
                        if i == 3 {
                            8
                        } else {
                            i + 1
                        }
                    } else if l == if i == 3 { 8 } else { 5 + i } {
                        4 + i
                    } else {
                        continue;
                    };
                    if v >> b & 1 != 0 {
                        continue;
                    }
                    let u = v ^ (1 << b) ^ (1 << l);
                    let d = rv(i, u).into_iter().find(|&(p, _)| p == v).unwrap().1;
                    eq.entry((u, t, a)).or_default().push((h, -4 * d));
                }
                for s in 0..16 {
                    let (u, d) = rs(i, s);
                    if d != 0 && u == t {
                        eq.entry((v, s, a)).or_default().push((h, -4 * d));
                    }
                }
            }
            for row in eq.values() {
                e.push(row);
                check.push(row.clone())
            }
        }
        let free = n - e.rank;
        if free == 0 {
            continue;
        }
        let mut param = vec![vec![0i64; free]; n];
        let mut f = 0;
        for i in (0..n).rev() {
            if e.piv[i].is_empty() {
                param[i][f] = 1;
                f += 1
            } else {
                for &(l, v) in e.piv[i].iter().skip(1) {
                    for j in 0..free {
                        param[i][j] = (param[i][j] - v * param[l][j]) % P
                    }
                }
            }
        }
        // Recover integral null columns, and require them to kill the full exact matrix.
        for j in 0..free {
            let mut scale = 1i64;
            for r in &param {
                let v = r[j];
                let d = (1..=700)
                    .find(|d| ((d * v + P / 2).rem_euclid(P) - P / 2).abs() <= 700)
                    .unwrap();
                scale = scale * d / gcd(scale as i128, d as i128) as i64;
            }
            assert!((1..P).contains(&scale));
            for r in &mut param {
                r[j] = (r[j] * scale + P / 2).rem_euclid(P) - P / 2;
            }
            for r in &check {
                assert_eq!(r.iter().map(|&(i, a)| a * param[i][j]).sum::<i64>(), 0)
            }
        }
        let mut small: Small = Default::default();
        for j in 0..if k == 1 { 8 } else { 5 } {
            let mut y = M::new();
            for (coef, i, bits) in low(k, j) {
                for t in 0..16 {
                    let mut a = t;
                    let mut d = coef * sg(t & 10);
                    for h in (4..8).rev() {
                        if bits >> h & 1 != 0 {
                            let (u, b) = op(a, h);
                            a = u;
                            d *= b
                        }
                    }
                    if d == 0 {
                        continue;
                    }
                    for m in 0..256 {
                        if let Some(&h) = c.get(&(i, 15 - t, m)) {
                            let (p, s) = gam(a, m);
                            if s == 0 {
                                continue;
                            }
                            let r = y.entry(p).or_insert(vec![0; free]);
                            for l in 0..free {
                                r[l] += d * s * param[h][l]
                            }
                        }
                    }
                }
            }
            for (p, v) in y {
                let r: Row = v.into_iter().enumerate().filter(|x| x.1 != 0).collect();
                if !r.is_empty() {
                    small[j].insert(p, r);
                }
            }
        }
        println!(
            "{} {:?} n {} trace {} highest {} dim {}",
            k,
            w,
            n,
            trace,
            free,
            dim(w)
        );
        out.insert(w, (free, small));
    }
    assert_eq!(
        out.iter().map(|(&w, (n, _))| n * dim(w)).sum::<usize>(),
        256 * if k == 1 { 128 } else { 672 }
    );
    out
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}
fn rank(n: usize, rows: &[Row]) -> usize {
    let mut basis = vec![vec![]; n];
    let mut rank = 0;
    for r in rows {
        let mut v = vec![0i128; n];
        for &(i, c) in r {
            v[i] += c as i128
        }
        for i in 0..n {
            if v[i] == 0 {
                continue;
            }
            if basis[i].is_empty() {
                basis[i] = v;
                rank += 1;
                break;
            }
            let b = &basis[i];
            let x = v[i];
            for j in i..n {
                v[j] = v[j] * b[i] - x * b[j]
            }
            let d = v.iter().fold(0, |a, &b| gcd(a, b));
            if d > 1 {
                for y in &mut v {
                    *y /= d
                }
            }
        }
    }
    rank
}
type Block = M<W, (usize, Small)>;
fn solve(z: &Block, b: &Block, m: usize, h: usize) -> (usize, usize, usize) {
    let mut all = 0;
    let mut use_z = 0;
    let mut use_b = 0;
    let blank = (0, Small::default());
    for &w in z
        .keys()
        .chain(b.keys())
        .collect::<std::collections::BTreeSet<_>>()
    {
        let (n, zz) = z.get(&w).unwrap_or(&blank);
        let (l, bb) = b.get(&w).unwrap_or(&blank);
        let mut rows = vec![];
        let shift = |r: &Row| r.iter().map(|&(i, v)| (i + n, v)).collect::<Row>();
        for (&a, r) in &zz[3] {
            let mut v = r.clone();
            if let Some(q) = bb[0].get(&a) {
                v.extend(shift(q))
            }
            rows.push(v)
        }
        for (&a, r) in &bb[0] {
            if !zz[3].contains_key(&a) {
                rows.push(shift(r))
            }
        }
        for i in 0..8 {
            if m >> i & 1 == 0 {
                rows.extend(zz[i].values().cloned())
            }
        }
        for i in 0..5 {
            if h >> i & 1 == 0 {
                rows.extend(bb[i].values().map(shift))
            }
        }
        let d = n + l;
        let r = rank(d, &rows);
        if d == r {
            continue;
        }
        all += (d - r) * dim(w);
        for i in 0..8 {
            if m >> i & 1 != 0 && use_z >> i & 1 == 0 {
                let mut a = rows.clone();
                a.extend(zz[i].values().cloned());
                if rank(d, &a) > r {
                    use_z |= 1 << i
                }
            }
        }
        for i in 0..5 {
            if h >> i & 1 != 0 && use_b >> i & 1 == 0 {
                let mut a = rows.clone();
                a.extend(bb[i].values().map(shift));
                if rank(d, &a) > r {
                    use_b |= 1 << i
                }
            }
        }
    }
    (all, use_z, use_b)
}
fn main() {
    comm();
    let z = single(1);
    let b = single(4);
    let cost = [
        14652, 54990, 123201, 181181, 63162, 310860, 767151, 1169707, 3195731, 4489485, 2870868,
    ];
    let size = [9, 36, 84, 126, 44, 231, 594, 924, 2772, 4158, 2772];
    let mut best = M::new();
    let mut count = M::new();
    let mut check = M::new();
    for line in include_str!("ten_v19highest.log")
        .lines()
        .filter(|l| l.starts_with("pure "))
    {
        let f: Vec<_> = line.split_whitespace().collect();
        check.insert(
            (
                f[1].parse::<usize>().unwrap(),
                f[2].parse::<usize>().unwrap(),
            ),
            f[4].parse::<usize>().unwrap(),
        );
    }
    for m in (0usize..256).step_by(2) {
        for h in 0usize..32 {
            if m >> 3 & 1 != h & 1 {
                continue;
            }
            let (d, x, y) = solve(&z, &b, m, h);
            if h == 0 {
                assert_eq!(check[&(1, m)], d)
            }
            if m == 0 {
                assert_eq!(check[&(4, h)], d)
            }
            if x != m || y != h || d == 0 {
                continue;
            }
            let mask = m | ((h & 30) << 6);
            let mut p = if m != 0 { 299904 } else { 0 };
            if h != 0 {
                p += 1365728
            }
            let mut l = 0;
            for i in 0..11 {
                if mask >> i & 1 != 0 {
                    p += cost[i];
                    l += size[i]
                }
            }
            println!("masks {m} {h} kernel {d} L>= {l} D>= {p}");
            let k = (m != 0, h != 0, h & 1 != 0);
            best.entry(k)
                .and_modify(|q: &mut (i32, usize, usize)| *q = (*q).min((p, m, h)))
                .or_insert((p, m, h));
            *count.entry(k).or_insert(0) += 1;
        }
    }
    println!("counts {:?} minima {:?}", count, best);
}
