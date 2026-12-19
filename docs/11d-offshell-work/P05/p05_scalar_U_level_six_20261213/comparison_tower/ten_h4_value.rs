use std::collections::BTreeMap as M;
type W = [i32; 4];
const P: i64 = 65521;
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
type Row = M<(u32, u32), i64>;
fn lc(r: &Row) -> Row {
    let mut out = Row::new();
    for (&(s, f), &x) in r {
        for i in 0..9 {
            if f >> i & 1 == 0 {
                continue;
            }
            let (a, d) = op(s, i);
            let h = f ^ (1 << i);
            for j in 0..9 {
                if h >> j & 1 != 0 {
                    continue;
                }
                let (b, e) = op(a, if j == 8 { 8 } else { j ^ 4 });
                *out.entry((b, h | (1 << j))).or_default() +=
                    x * d * e * sgn(f, i) * sgn(h, j) * if j == 8 { 1 } else { 2 };
            }
        }
    }
    out.retain(|_, x| *x != 0);
    out
}
fn residual(r: &Row, roots: &[i64]) -> Row {
    let mut z = r.clone();
    for &t in roots {
        let mut d = lc(&z);
        for (&i, &x) in &z {
            *d.entry(i).or_default() -= t * x;
        }
        d.retain(|_, x| *x != 0);
        z = d;
    }
    z
}
type T = (u32, u32, u32);
type U = M<T, i64>;
fn act(u: &U) -> U {
    let mut out = U::new();
    for (&(r, s, f), &x) in u {
        for ((q, g), d) in lc(&M::from([((s, f), x)])) {
            *out.entry((r, q, g)).or_default() += d;
        }
    }
    out.retain(|_, z| *z != 0);
    out
}
fn shift(u: &U, k: i64) -> U {
    let mut y = act(u);
    for (&t, &v) in u {
        *y.entry(t).or_default() -= k * v;
    }
    y.retain(|_, z| *z != 0);
    y
}
fn flip(u: &U) -> U {
    u.iter().map(|(&(r, s, f), &x)| ((s, r, f), x)).collect()
}
fn raise(u: &U, j: u32) -> U {
    let mut y = U::new();
    for (&(r, s, f), &x) in u {
        for a in 0..2 {
            let (c, d) = op(if a == 0 { r } else { s }, if j == 3 { 8 } else { j + 5 });
            let (z, e) = op(c, j);
            *y.entry(if a == 0 { (z, s, f) } else { (r, z, f) })
                .or_default() += x * d * e;
        }
        for (a, z, d) in if j == 3 {
            [(8, 3, 2), (7, 8, -1)]
        } else {
            [(j + 1, j, 1), (j + 4, j + 5, -1)]
        } {
            if f >> a & 1 == 0 || f >> z & 1 == 1 {
                continue;
            }
            let h = f ^ (1 << a);
            *y.entry((r, s, h | (1 << z))).or_default() += x * d * sgn(f, a) * sgn(h, z);
        }
    }
    y.retain(|_, z| *z != 0);
    y
}
type K = (u32, u32, u32, u32);
type RowN = M<usize, i128>;
fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}
fn clean(r: &mut RowN) {
    r.retain(|_, x| *x != 0);
    let d = r.values().copied().fold(0, gcd);
    if d > 1 {
        for v in r.values_mut() {
            *v /= d
        }
    }
}
struct Solve {
    n: usize,
    p: M<usize, RowN>,
    vis: usize,
}
impl Solve {
    fn push(&mut self, mut r: RowN) -> bool {
        clean(&mut r);
        while let Some((&j, &x)) = r.first_key_value() {
            if j == self.n {
                return false;
            }
            if let Some(s) = self.p.get(&j) {
                let y = s[&j];
                let d = gcd(x, y);
                for z in r.values_mut() {
                    *z *= y / d;
                }
                for (&k, &v) in s {
                    *r.entry(k).or_default() -= v * (x / d);
                }
                self.vis += s.len();
                assert!(self.vis < 200000000);
                clean(&mut r);
            } else {
                self.p.insert(j, r);
                break;
            }
        }
        true
    }
}
fn main() {
    let path = U::from([
        ((15, 3, 13), 2),
        ((15, 5, 11), -2),
        ((15, 7, 265), 1),
        ((15, 9, 7), 2),
        ((15, 11, 261), -1),
        ((15, 13, 259), 1),
        ((15, 15, 35), 1),
        ((15, 15, 69), 1),
        ((15, 15, 137), 1),
    ]);
    assert!((0..4).all(|j| raise(&path, j).is_empty()) && shift(&path, 12).is_empty());
    for h in [3, 2] {
        let v = if h == 3 { [3, 3, 3, 1] } else { [3, 3, 1, 1] };
        let seed = if h == 3 {
            U::from([((0, 15, 7), 1)])
        } else {
            act(&U::from([((0, 15, 7 | 0), 1)]))
        };
        let seed = if h == 3 {
            seed
        } else {
            let raw = U::from([((0, 15, 259), 1)]);
            shift(&shift(&act(&raw), 21), 12)
        };
        assert!(!seed.is_empty() && shift(&seed, if h == 3 { 0 } else { 5 }).is_empty());
        for j in 0..4 {
            let mut re = raise(&seed, j);
            for (&(_, s, f), &x) in &seed {
                for (i, d) in raise(&U::from([((0, 15, 7), 1)]), j) {
                    *re.entry((i.0, s, f)).or_default() -= d * x
                }
            }
            assert!(re.values().all(|x| *x == 0));
        }
        let mut rhs = M::<K, i64>::new();
        for (&(_, s, f), &x) in &seed {
            for a in 0..16 {
                let y = x * sg(a & 10);
                *rhs.entry((a, 15 - a, s, f)).or_default() += 14400 * y;
                let input = U::from([((s, 15 - a, f), y)]);
                let core = shift(&shift(&input, 21), 12);
                for (&(r, t, b), &z) in &act(&core) {
                    for ix in [(a, r, t, b), (r, a, t, b)] {
                        *rhs.entry(ix).or_default() -= 12 * z;
                    }
                }
                for (&(r, t, b), &z) in &shift(&core, 5) {
                    for ix in [(a, r, t, b), (r, a, t, b)] {
                        *rhs.entry(ix).or_default() += 7 * z;
                    }
                }
            }
        }
        rhs.retain(|_, x| *x != 0);
        let mut vars = vec![];
        for f in (0u32..512).filter(|z| z.count_ones() == 3) {
            for a in 0..16 {
                for r in 0..16 {
                    for t in r + 1..16 {
                        if plus(plus(wt(a), wt(r)), plus(wt(t), weight(f, axis))) == v {
                            vars.push((a, r, t, f));
                        }
                    }
                }
            }
        }
        let n = vars.len();
        let mut sys = Solve {
            n,
            p: M::new(),
            vis: 0,
        };
        let mut rows = M::<(u32, K), RowN>::new();
        let mut h4 = vec![RowN::new(); 2];
        let flipped = flip(&path);
        let tests = [flipped.clone(), act(&flipped)];
        for (i, &(a, r, t, f)) in vars.iter().enumerate() {
            for (r, t, x) in [(r, t, 1), (t, r, -1)] {
                for ix in [(a, r, t, f), (r, a, t, f)] {
                    *rows.entry((0, ix)).or_default().entry(i).or_default() += x;
                }
                let item = U::from([((r, t, f), 1)]);
                for ((b, c, g), d) in shift(&act(&item), 5) {
                    *rows
                        .entry((1, (a, b, c, g)))
                        .or_default()
                        .entry(i)
                        .or_default() += x * d as i128;
                }
                for j in 0..4 {
                    let (c, d) = op(a, if j == 3 { 8 } else { j + 5 });
                    let (z, e) = op(c, j);
                    if d * e != 0 {
                        *rows
                            .entry((j + 2, (z, r, t, f)))
                            .or_default()
                            .entry(i)
                            .or_default() += x * (d * e) as i128;
                    }
                    for ((b, c, g), d) in raise(&item, j) {
                        *rows
                            .entry((j + 2, (a, b, c, g)))
                            .or_default()
                            .entry(i)
                            .or_default() += x * d as i128;
                    }
                }
                if a == if h == 3 { 6 } else { 2 } {
                    for j in 0..2 {
                        if let Some(&y) = tests[j].get(&(r, t, f)) {
                            *h4[j].entry(i).or_default() +=
                                x * y as i128 * if f >> 8 == 1 { 2 } else { 1 };
                        }
                    }
                }
            }
        }
        for (ix, d) in rhs {
            rows.entry((0, ix)).or_default().insert(n, -(d as i128));
        }
        let all = rows.clone();
        for (ix, r) in rows {
            assert!(sys.push(r), "inconsistent {ix:?}");
        }
        println!("V{h} before {}/{} visits {}", sys.p.len(), n, sys.vis);
        assert_eq!(sys.p.len(), n);
        let mut y = vec![0i128; n + 1];
        let mut den = 1i128;
        for (&i, r) in sys.p.iter().rev() {
            y[n] = den;
            let v = -r.iter().map(|(&j, &c)| y[j] * c).sum::<i128>();
            let d = r[&i];
            let f = d.abs() / gcd(d, v);
            for z in &mut y {
                *z *= f
            }
            den *= f;
            y[i] = v * f / d;
        }
        let eval = |r: &RowN| r.iter().map(|(&i, &x)| x * y[i]).sum::<i128>();
        assert!(all.values().all(|r| eval(r) == 0));
        assert_eq!(eval(&h4[0]), 0);
        let res = eval(&h4[1]);
        assert_ne!(res, 0);
        println!(
            "V{h} {} entries, {} nonempty equations; den {den} H4 {res}",
            n,
            all.values().filter(|r| r.values().any(|&x| x != 0)).count()
        );
        let mut vec = M::<K, i128>::new();
        for (i, &(a, r, t, f)) in vars.iter().enumerate() {
            if y[i] != 0 {
                vec.insert((a, r, t, f), y[i]);
                vec.insert((a, t, r, f), -y[i]);
            }
        }
        println!("nonzero {}", vec.len());
        let mut err = 0;
        for (&(a, r, t, f), &x) in &vec {
            if x + vec.get(&(r, a, t, f)).copied().unwrap_or(0) != 0 {
                err += 1
            }
        }
        assert!(err > 0);
        println!("wrong-normalization detected {err}");
    }
}
