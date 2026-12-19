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
    plus([0, 0, 0, 4], weight(m, wt))
}
fn gam(a: u32, m: u32) -> (u32, i64) {
    let i = a.min(15 - a);
    if (m >> i & 1 == 1) != (a >= 8) {
        return (m, 0);
    }
    (
        m ^ (1 << i),
        sgn(m, i) * if a < 8 { 1 } else { 2 * sg(a & 10) },
    )
}
fn metric(i: u32) -> i64 {
    if i == 8 {
        1
    } else {
        (P + 1) / 2
    }
}
// Antisymmetric product, including a null pair.
fn blade(m: u32, t: u32) -> (u32, i64) {
    if m == 0 {
        return (t, 1);
    }
    let i = m.trailing_zeros();
    let r = m & (m - 1);
    let (v, c) = blade(r, t);
    let (mut u, b) = op(v, i);
    let mut a = c * b % P;
    let k = dual(i);
    if r >> k & 1 != 0 {
        let (w, d) = blade(r ^ (1 << k), t);
        if a != 0 && d != 0 {
            assert_eq!(w, u)
        }
        if a == 0 {
            u = w;
        }
        a = (a - d * sgn(r, k) * metric(i)) % P;
    }
    (u, a)
}
type Term = (u32, u32, i64); // axis, wedge mask, coefficient
fn split(m: u32) -> Vec<Term> {
    (0..9)
        .filter(|i| m >> i & 1 != 0)
        .map(|i| (i, m ^ (1 << i), sgn(m, i)))
        .collect()
}
fn hook(i: u32, m: u32) -> Vec<Term> {
    let j = m.count_ones() as i64;
    let mut v = vec![(i, m, 1)];
    if m >> i & 1 == 0 {
        for (k, t, c) in split(m | (1 << i)) {
            v.push((k, t, -c * sgn(m, i) * inv(j + 1) % P))
        }
    }
    let d = dual(i);
    if m >> d & 1 != 0 {
        let n = m ^ (1 << d);
        for k in 0..9 {
            let a = dual(k);
            if n >> a & 1 == 0 {
                v.push((
                    k,
                    n | (1 << a),
                    -metric(i) * mu(k) * sgn(m, d) * sgn(n, a) % P * inv(10 - j) % P,
                ))
            }
        }
    }
    v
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
fn orbit(w: W) -> usize {
    let mut n = 24;
    let mut seen = M::new();
    for k in w {
        let c = seen.entry(k).or_insert(0);
        *c += 1;
        n /= *c;
        if k > 0 {
            n *= 2
        }
    }
    n
}
fn main() {
    for a in 0..16 {
        for b in 0..16 {
            for m in 0..256 {
                let (u, c) = gam(a, m);
                let (v, d) = gam(b, u);
                let (x, e) = gam(b, m);
                let (y, f) = gam(a, x);
                let rhs = if a + b == 15 { 2 * sg(a & 10) } else { 0 };
                assert_eq!(c * d + e * f, rhs);
                if c * d != 0 && e * f != 0 {
                    assert_eq!(v, y)
                }
                if rhs != 0 {
                    assert!(c * d != 0 && v == m || e * f != 0 && y == m)
                }
                if c != 0 {
                    assert_eq!(fw(u), plus(wt(a), fw(m)))
                }
            }
        }
    }
    let mut fc = M::new();
    let mut cols: M<W, M<Col, usize>> = M::new();
    for m in 0..256 {
        fc.entry(fw(m)).or_insert(vec![]).push(m);
        for i in 0..9 {
            for t in 0..16 {
                let w = plus(fw(m), plus(axis(dual(i)), wt(15 - t)));
                if dom(w) {
                    let c = cols.entry(w).or_default();
                    c.insert((i, t, m), c.len());
                }
            }
        }
    }
    assert_eq!(
        cols.iter().map(|(&w, c)| orbit(w) * c.len()).sum::<usize>(),
        9 * 16 * 256
    );
    let mut channels: [Vec<(W, Vec<Term>)>; 8] = std::array::from_fn(|_| vec![]);
    for m in 1u32..512 {
        let j = m.count_ones() as usize;
        if j > 4 {
            continue;
        }
        channels[j - 1].push((weight(m, axis), split(m)));
        for i in 0..9 {
            channels[j + 3].push((plus(axis(i), weight(m, axis)), hook(i, m)))
        }
    }
    let mut tot = [0usize; 256];
    let mut bound = [0usize; 256];
    for (&w, c) in &cols {
        let n = c.len();
        let mut e = Elim::new(n);
        for t in 0..16 {
            for &out in fc.get(&plus(w, wt(t))).into_iter().flatten() {
                let mut r = vec![];
                for i in 0..9 {
                    let (u, a) = op(t, dual(i));
                    if a != 0 {
                        r.push((c[&(i, u, out)], a * mu(i)))
                    }
                }
                e.push(&r)
            }
        }
        let trace = e.rank;
        let mut rows: [Vec<Row>; 8] = std::array::from_fn(|_| vec![]);
        for j in 0..8 {
            for (h, v) in &channels[j] {
                for &out in fc.get(&plus(w, *h)).into_iter().flatten() {
                    let mut r = vec![];
                    for &(i, m, b) in v {
                        for t in 0..16 {
                            let (a, d) = blade(m, t);
                            if d == 0 {
                                continue;
                            }
                            let (input, u) = gam(15 - a, out);
                            if u == 0 {
                                continue;
                            }
                            let (z, k) = gam(a, input);
                            assert_eq!(z, out);
                            assert_ne!(k, 0);
                            r.push((c[&(i, 15 - t, input)], b * d * sg(t & 10) * k % P));
                        }
                    }
                    if !r.is_empty() {
                        rows[j].push(r)
                    }
                }
            }
        }
        for j in [0, 3] {
            for r in &rows[j] {
                e.push(r)
            }
        }
        println!(
            "delta {:?} cols {} trace {} G1+G4 cumulative {} rows {:?}",
            w,
            n,
            trace,
            e.rank,
            rows.each_ref().map(|r| r.len())
        );
        for mask in 0..256 {
            if mask & 9 != 0 {
                continue;
            }
            let mut h = e.clone();
            for j in [7, 6, 5, 4, 2, 1] {
                if mask >> j & 1 == 0 {
                    for r in &rows[j] {
                        h.push(r)
                    }
                }
                if h.rank == n {
                    break;
                }
            }
            let k = n - h.rank;
            tot[mask] += k * orbit(w);
            bound[mask] += k;
            if k > 0 && mask.count_ones() <= 4 {
                println!("  mask {} null {}", mask, k)
            }
        }
    }
    println!("mask : (dominant null sum, orbit total)");
    for i in 0..256 {
        if i & 9 == 0 {
            println!("{} : {:?}", i, (bound[i], tot[i]))
        }
    }
    assert_eq!(tot[20], 1);
}
