use std::collections::{BTreeMap as M, VecDeque};
type W = [i32; 4];
type P = [i128; 2];
type G = (i128, i128);
const Q: i128 = 65521;
fn sg(m: u32) -> i128 {
    if m.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn wedge(m: u32, a: u32) -> i128 {
    if m >> a & 1 != 0 {
        0
    } else {
        sg(m & ((1 << a) - 1))
    }
}
fn op(x: u32, h: u32) -> (u32, i128) {
    if h == 8 {
        return (x, sg(x));
    }
    let j = h % 4;
    if (x >> j & 1 != 0) != (h >= 4) {
        return (x, 0);
    }
    (x ^ (1 << j), sg(x & ((1 << j) - 1)))
}
fn wt(x: u32) -> W {
    std::array::from_fn(|i| if x >> i & 1 == 1 { 1 } else { -1 })
}
fn plus(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn minus(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] - y[i])
}
fn wtm(m: u32) -> W {
    (0..16)
        .filter(|x| m >> x & 1 != 0)
        .map(wt)
        .fold([0; 4], plus)
}
fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}
fn prod(a: G, b: G) -> G {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}
fn gp(m: u32, x: u32) -> (u32, G) {
    let mut x = x;
    let mut v = (1, 0);
    for h in (0..9).rev().filter(|&i| m >> i & 1 != 0) {
        if h == 8 {
            v = prod(v, (sg(x), 0));
            continue;
        }
        let j = h / 2;
        let s = sg(x & ((1 << j) - 1));
        let create = x >> j & 1 == 0;
        x ^= 1 << j;
        v = prod(
            v,
            if h % 2 == 0 {
                (s, 0)
            } else {
                (0, if create { -s } else { s })
            },
        );
    }
    (x, v)
}
// Literal Clifford highest vector on three spinors: external letter, inner letter, top.
fn injection(r: u32) -> M<(u32, u32, u32), G> {
    let mut out = M::new();
    for m in (0..512u32).filter(|m| m.count_ones() == r) {
        for a in 0..4u32 {
            let w = (1 << (a & 1)) | (1 << (2 + ((a >> 1) & 1)));
            if m & w != w {
                continue;
            }
            let rest = m ^ w;
            let (i, h) = gp(rest, 15);
            let orient = (0..9)
                .filter(|&j| w >> j & 1 != 0)
                .map(|j| sg(rest & ((1 << j) - 1)))
                .product();
            let h = prod(
                h,
                prod(
                    (orient, 0),
                    [(1, 0), (0, 1), (-1, 0)][a.count_ones() as usize],
                ),
            );
            for l in 0..16 {
                let (j, b) = gp(m, l);
                let z = prod(h, prod(b, (sg(l & 10), 0)));
                let e = out.entry((i, j, 15 - l)).or_insert((0, 0));
                e.0 += z.0;
                e.1 += z.1;
            }
        }
    }
    out.retain(|_, v| *v != (0, 0));
    out
}
fn lowering(a: u32, i: u32) -> (u32, i128) {
    let (b, c) = op(a, 4 + i);
    let (g, h) = op(b, if i == 3 { 8 } else { i + 1 });
    (g, c * h)
}
fn raising(a: u32, i: u32) -> (u32, i128) {
    let (b, c) = op(a, if i == 3 { 8 } else { 5 + i });
    let (g, h) = op(b, i);
    (g, c * h)
}
type R = M<(u32, u32), P>;
fn act(r: &R, i: u32, down: bool) -> R {
    let mut s = R::new();
    let op = if down { lowering } else { raising };
    let mut add = |m, a, k, p: P| {
        if k != 0 {
            let q = s.entry((m, a)).or_insert([0, 0]);
            for v in 0..2 {
                q[v] += k * p[v];
            }
        }
    };
    for (&(m, h), &p) in r {
        let (b, c) = op(h, i);
        add(m, b, c, p);
        for a in (0..16).filter(|&a| m >> a & 1 != 0) {
            let (b, c) = op(a, i);
            if c == 0 {
                continue;
            }
            let n = m ^ (1 << a);
            add(n | (1 << b), h, c * sg(m & ((1 << a) - 1)) * wedge(n, b), p);
        }
    }
    s.retain(|_, v| *v != [0, 0]);
    let d = s.values().flatten().copied().fold(0, gcd).max(1);
    for v in s.values_mut().flatten() {
        *v /= d;
    }
    s
}
fn inv(mut x: i128) -> i128 {
    let mut n = Q - 2;
    let mut out = 1;
    while n != 0 {
        if n % 2 != 0 {
            out = out * x % Q;
        }
        n /= 2;
        x = x * x % Q;
    }
    out
}
fn orbit() -> M<W, Vec<R>> {
    let g: Vec<_> = (2..=4).map(injection).collect();
    let empty = (0, 0);
    let e = |s: usize, k| *g[s].get(&k).unwrap_or(&empty);
    let dot = |r: usize, s: usize, flip: bool| -> i128 {
        g[r].iter()
            .map(|(&(a, b, c), &(x, y))| {
                let (u, v) = e(s, if flip { (b, a, c) } else { (a, b, c) });
                x * u + y * v
            })
            .sum()
    };
    let d = dot(0, 0, false);
    assert!(d > 0);
    let de = [[1, 0, 0], [0, 5, 0], [0, 0, 10]];
    let fe = [[1, 5, -10], [5, -15, -10], [-10, -10, -20]];
    for i in 0..3 {
        for j in 0..3 {
            assert_eq!(dot(i, j, false), d * de[i][j]);
            assert_eq!(4 * dot(i, j, true), d * fe[i][j]);
        }
    }
    println!("Fock normalization: D_2={d}, D/D_2=diag(1,5,10), 4F/D_2={fe:?}");
    for a in 0..16 {
        for b in 0..16 {
            for c in 0..16 {
                let s: [G; 3] = std::array::from_fn(|r| e(r, (a, b, c)));
                let t: [G; 3] = std::array::from_fn(|r| e(r, (b, a, c)));
                for j in 0..2 {
                    assert_eq!(
                        5 * (s[0].as_array()[j] - t[0].as_array()[j]) + s[1].as_array()[j]
                            - t[1].as_array()[j]
                            - s[2].as_array()[j]
                            + t[2].as_array()[j],
                        0
                    );
                }
            }
        }
    }
    let mut root = R::new();
    for s in 0..2 {
        for (&(a, b, c), &(x, y)) in &g[2 * s] {
            assert_eq!(y, 0);
            if a == b {
                continue;
            }
            let u = root.entry(((1 << a) | (1 << b), c)).or_insert([0, 0]);
            u[s] += if a < b { x } else { -x };
        }
    }
    root.retain(|_, v| *v != [0, 0]);
    for i in 0..4 {
        assert!(act(&root, i, false).is_empty());
    }
    let mut q = VecDeque::from([root]);
    let mut out = M::<W, Vec<R>>::new();
    let mut piv = M::<W, M<(u32, u32), M<(u32, u32), i128>>>::new();
    let mut all = 0;
    while let Some(vec) = q.pop_front() {
        let Some((&(m, h), _)) = vec.first_key_value() else {
            continue;
        };
        let w = plus(wtm(m), wt(h));
        for &(m, h) in vec.keys() {
            assert_eq!(plus(wtm(m), wt(h)), w);
        }
        let mut row = vec
            .iter()
            .filter_map(|(&a, p)| {
                if p[0] % Q == 0 {
                    None
                } else {
                    Some((a, p[0].rem_euclid(Q)))
                }
            })
            .collect::<M<_, _>>();
        let ps = piv.entry(w).or_default();
        while let Some((&a, &n)) = row.first_key_value() {
            if let Some(p) = ps.get(&a) {
                for (&b, &c) in p {
                    let v = (row.get(&b).copied().unwrap_or(0) - n * c).rem_euclid(Q);
                    if v == 0 {
                        row.remove(&b);
                    } else {
                        row.insert(b, v);
                    }
                }
            } else {
                let s = inv(n);
                for v in row.values_mut() {
                    *v = *v * s % Q;
                }
                ps.insert(a, row);
                all += 1;
                out.entry(w).or_default().push(vec.clone());
                for i in 0..4 {
                    q.push_back(act(&vec, i, true));
                }
                break;
            }
        }
    }
    assert_eq!(all, 432);
    println!(
        "T2 equivariant paired orbit: {all} independent weight vectors, {} weights",
        out.len()
    );
    out
}
trait Components {
    fn as_array(self) -> [i128; 2];
}
impl Components for G {
    fn as_array(self) -> [i128; 2] {
        [self.0, self.1]
    }
}
type Basis = M<usize, Vec<i128>>;

fn put(mut v: Vec<i128>, p: &mut Basis) {
    while let Some(j) = v.iter().position(|&x| x % Q != 0) {
        if let Some(w) = p.get(&j) {
            let a = v[j];
            for i in j..v.len() {
                v[i] = (v[i] - a * w[i]) % Q;
            }
        } else {
            let r = inv(v[j].rem_euclid(Q));
            for x in &mut v {
                *x = (*x * r).rem_euclid(Q);
            }
            p.insert(j, v);
            break;
        }
    }
}
fn rr(a: i128) -> (i128, i128) {
    let mut best = (Q, 1);
    for d in 1..=180 {
        let b = (a * d + Q / 2).rem_euclid(Q) - Q / 2;
        if b.abs() + d < best.0.abs() + best.1 {
            best = (b, d)
        }
    }
    best
}
fn main() {
    let k = 10u32;
    let o = orbit();
    let mut all = M::<W, Vec<(u32, u32)>>::new();
    let mut sm = M::<W, Vec<u32>>::new();
    for m in 0..65536u32 {
        match m.count_ones() {
            n if n == k => {
                for h in 0..16 {
                    all.entry(plus(wtm(m), wt(h))).or_default().push((m, h));
                }
            }
            n if n == k - 1 || n == k - 2 => sm.entry(wtm(m)).or_default().push(m),
            _ => {}
        }
    }
    let (mut count, mut width) = (0, 0);
    for (&w, cols) in &all {
        if w != [3, 1, 1, 1] && w != [3; 4] {
            continue;
        }
        let n = cols.len();
        count += 1;
        width += n;
        let idx = |m, h| cols.binary_search(&(m, h)).unwrap();
        let mut p = Basis::new();
        let mut literal_rows = Vec::new();
        let mut use_row = |row: Vec<((u32, u32), i128)>| {
            let row: Vec<_> = row.into_iter().map(|((m, h), x)| (idx(m, h), x)).collect();
            let mut v = vec![0; n];
            for &(i, x) in &row {
                v[i] += x;
            }
            literal_rows.push(row);
            put(v, &mut p);
        };
        for i in 0..4u32 {
            let mut root = [0; 4];
            root[i as usize] = 2;
            if i < 3 {
                root[i as usize + 1] = -2;
            }
            for &(m, h) in all.get(&plus(w, root)).into_iter().flatten() {
                let mut row = vec![];
                let (b, c) = lowering(h, i);
                if c != 0 {
                    row.push(((m, b), c));
                }
                for a in (0..16).filter(|x| m >> x & 1 != 0) {
                    let (b, c) = lowering(a, i);
                    let s = m ^ (1 << a);
                    let d = c * sg(m & ((1 << a) - 1)) * wedge(s, b);
                    if d != 0 {
                        row.push(((s | (1 << b), h), d));
                    }
                }
                use_row(row);
            }
        }
        for h in 0..9 {
            let blade = (0..16)
                .filter_map(|l| {
                    let (a, c) = op(l, h);
                    if c == 0 {
                        None
                    } else {
                        Some((a, 15 - l, c * sg(l & 10)))
                    }
                })
                .collect::<Vec<_>>();
            let (a, b, _) = blade[0];
            let bwt = plus(wt(a), wt(b));
            for &m in sm
                .get(&minus(w, bwt))
                .into_iter()
                .flatten()
                .filter(|m| m.count_ones() == k - 1)
            {
                use_row(
                    blade
                        .iter()
                        .filter_map(|&(a, b, c)| {
                            let d = c * wedge(m, a);
                            if d == 0 {
                                None
                            } else {
                                Some(((m | (1 << a), b), d))
                            }
                        })
                        .collect(),
                );
            }
        }

        let kers: Vec<_> = (0..n)
            .filter(|j| !p.contains_key(j))
            .map(|j| {
                let mut v = vec![0i128; n];
                v[j] = 1;
                for (&i, row) in p.iter().rev() {
                    v[i] = (-(i + 1..n).map(|b| row[b] * v[b]).sum::<i128>()).rem_euclid(Q);
                }
                let a: Vec<_> = v.into_iter().map(rr).collect();
                let mul = a.iter().fold(1i128, |d, &(_, m)| d / gcd(d, m) * m);
                let u: Vec<_> = a.into_iter().map(|(b, d)| b * (mul / d)).collect();
                assert!(literal_rows.iter().all(|r| r
                    .iter()
                    .map(|&(h, c)| u[h] * c)
                    .sum::<i128>()
                    == 0));
                u
            })
            .collect();
        let d = kers.len();
        println!(
            "degree 10 {w:?} width {n} G1+lower {} nullity {d} checked literal {} max {}",
            p.len(),
            literal_rows.len(),
            kers.iter().flatten().map(|x| x.abs()).max().unwrap_or(0)
        );
        if d == 0 {
            continue;
        }
        let mut pairs = Basis::new();
        for (&u, vec) in &o {
            for &m in sm
                .get(&minus(w, u))
                .into_iter()
                .flatten()
                .filter(|m| m.count_ones() == k - 2)
            {
                for (i, r) in vec.iter().enumerate() {
                    let mut v = vec![0; 2 * d];
                    for (&(a, b), coef) in r {
                        if m & a != 0 {
                            continue;
                        }
                        let sign = (0..16)
                            .filter(|&h| a >> h & 1 != 0)
                            .map(|h| sg(m & ((1 << h) - 1)))
                            .product::<i128>();
                        for j in 0..2 {
                            for (l, z) in kers.iter().enumerate() {
                                v[j * d + l] += sign * z[idx(m | a, b)] * coef[j];
                            }
                        }
                    }
                    let n = pairs.len();
                    put(v.clone(), &mut pairs);
                    if pairs.len() > n {
                        println!("independent orbit {u:?} index {i} mask {m} pair {v:?}");
                    }
                }
            }
        }
        println!("pair rank {} of {}", pairs.len(), 2 * d);
    }
    assert_eq!(count, 2);
    println!("width {width}");
}
