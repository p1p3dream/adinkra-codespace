use std::collections::BTreeMap;
const P: i64 = 65521;
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
const ETA: [i64; 10] = [1, 1, -1, 1, -1, 1, -1, 1, -1, -1];
type V = Vec<(usize, i64)>;
type Op = Vec<V>;
fn inv(y: i64) -> i64 {
    let mut x = y.rem_euclid(P);
    let mut n = P - 2;
    let mut a = 1;
    while n > 0 {
        if n & 1 != 0 {
            a = a * x % P;
        }
        n >>= 1;
        x = x * x % P;
    }
    assert_ne!(a, 0);
    a
}
fn canon(mut v: V) -> V {
    v.sort_unstable_by_key(|x| x.0);
    let mut w: V = vec![];
    for (i, x) in v {
        if let Some((j, y)) = w.last_mut() {
            if *j == i {
                *y = (*y + x) % P;
                continue;
            }
        }
        w.push((i, x % P));
    }
    w.retain(|x| x.1 != 0);
    for t in &mut w {
        t.1 = t.1.rem_euclid(P);
    }
    w
}
fn q(i: usize, x: usize) -> (usize, i64) {
    let c = [0, 1, 2, 4, 8, 3, 5, 6];
    let k = c.iter().position(|&j| j == i || 15 - j == i).unwrap();
    let b = 1 << k;
    let neg = (x & (b - 1)).count_ones() % 2 == 1;
    let t = if c[k] == i {
        if x & b == 0 {
            1
        } else {
            0
        }
    } else if x & b != 0 {
        2 * H[i]
    } else {
        0
    };
    (x ^ b, if neg { -t } else { t })
}
fn gam(a: usize, s: usize) -> (usize, i64) {
    if a == 0 {
        return (s, if s.count_ones() % 2 == 0 { 1 } else { -1 });
    }
    let b = 8 >> ((a - 1) / 2);
    let t = if (s / (2 * b)).count_ones() % 2 == 0 {
        1
    } else {
        -1
    };
    (s ^ b, if a % 2 == 0 && s & b == 0 { -t } else { t })
}
fn frame(a: usize, b: usize, i: usize) -> (usize, i64) {
    let (j, x) = gam(a, i);
    let (k, y) = gam(b, j);
    (k, x * y)
}
type W = [i32; 4];
fn eigen(a: usize) -> Vec<(usize, i64)> {
    if a == 0 {
        vec![(0, 1)]
    } else {
        vec![(a - (1 - a % 2), 1), (a + a % 2, ETA[a])]
    }
}
// 8 times the spin lift of J_ij. Positive coordinate = odd+even.
fn op(i: usize, j: usize) -> Op {
    (0..256)
        .map(|x| {
            let mut z = vec![];
            for (a, l) in eigen(i) {
                for (b, r) in eigen(j) {
                    for t in 0..16 {
                        let (u, v) = frame(a, b, t);
                        let (y, h) = q(15 - t, x);
                        let (w, d) = q(u, y);
                        z.push((w, l * r * v * h * d * H[t]));
                    }
                }
            }
            canon(z)
        })
        .collect()
}
fn wt(a: usize) -> W {
    std::array::from_fn(|i| {
        if a == 2 * i + 1 {
            2
        } else if a == 2 * i + 2 {
            -2
        } else {
            0
        }
    })
}
fn plus(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn rev(a: usize) -> usize {
    if a == 0 {
        0
    } else if a % 2 == 1 {
        a + 1
    } else {
        a - 1
    }
}
fn key(a: usize, y: usize, x: usize) -> usize {
    a * 65536 + 256 * y + x
}
fn unpack(u: usize) -> (usize, usize, usize) {
    (u / 65536, u / 256 % 256, u % 256)
}
fn tr(op: &Op) -> Op {
    let mut a = vec![V::new(); op.len()];
    for (i, l) in op.iter().enumerate() {
        for &(j, k) in l {
            a[j].push((i, k));
        }
    }
    a
}
struct Root {
    left: Op,
    right: Op,
    i: usize,
    j: usize,
}
impl Root {
    fn new(i: usize, j: usize) -> Self {
        let left = op(i, j);
        Self {
            right: tr(&left),
            left,
            i,
            j,
        }
    }
    fn apply(&self, id: usize) -> V {
        let (a, y, x) = unpack(id);
        let mut out = vec![];
        if a == rev(self.i) {
            out.push((key(self.j, y, x), if a == 0 { 8 } else { 16 }));
        }
        if a == rev(self.j) {
            out.push((key(self.i, y, x), if a == 0 { -8 } else { -16 }));
        }
        for &(b, c) in &self.left[y] {
            out.push((key(a, b, x), c));
        }
        for &(b, c) in &self.right[x] {
            out.push((key(a, y, b), -c));
        }
        canon(out)
    }
}
fn lift(n: i64) -> i64 {
    if n > P / 2 {
        n - P
    } else {
        n
    }
}
fn null(cols: &[usize], roots: &[Root]) -> Vec<V> {
    let mut piv = BTreeMap::<usize, (V, V)>::new();
    let mut out = vec![];
    for &c in cols {
        let mut z: V = roots
            .iter()
            .enumerate()
            .flat_map(|(k, r)| {
                r.apply(c)
                    .into_iter()
                    .map(move |(i, a)| (k * 1000000 + i, a))
            })
            .collect();
        let mut e = vec![(c, 1)];
        while !z.is_empty() {
            let (i, n) = z[0];
            if let Some((w, v)) = piv.get(&i) {
                z.extend(w.iter().map(|&(j, x)| (j, -n * x)));
                z = canon(z);
                e.extend(v.iter().map(|&(j, x)| (j, -n * x)));
                e = canon(e);
            } else {
                let d = inv(n);
                for (_, x) in z.iter_mut().chain(&mut e) {
                    *x = *x * d % P;
                }
                piv.insert(i, (z.clone(), e.clone()));
                break;
            }
        }
        if z.is_empty() {
            let scale = (1..=1024)
                .min_by_key(|s| e.iter().map(|&(_, x)| lift(x * s % P).abs()).max().unwrap())
                .unwrap();
            for (_, x) in &mut e {
                *x = lift(*x * scale % P);
            }
            for r in roots {
                let mut y = BTreeMap::new();
                for &(i, x) in &e {
                    for (j, n) in r.apply(i) {
                        *y.entry(j).or_insert(0i64) += x * lift(n);
                    }
                }
                assert!(y.values().all(|&n| n == 0), "failed integer lift");
            }
            out.push(e);
        }
    }
    out
}
fn build(semi: bool) -> Vec<(W, Vec<V>)> {
    let mut weights = vec![[0i32; 4]; 256];
    for i in 0..4 {
        let a = op(2 * i + 1, 2 * i + 2);
        for (j, v) in a.iter().enumerate() {
            for &(k, n) in v {
                assert_eq!(k, j);
                assert_eq!(lift(n) % 8, 0);
                weights[j][i] = (-lift(n) / 8) as i32;
            }
        }
    }
    let rs = if semi {
        vec![(1, 4), (3, 6), (5, 8), (3, 2), (5, 4), (7, 6)]
    } else {
        vec![(1, 4), (3, 6), (5, 8), (7, 0)]
    };
    let roots: Vec<_> = rs.into_iter().map(|(i, j)| Root::new(i, j)).collect();
    let mut data = BTreeMap::<W, Vec<usize>>::new();
    let weight = |id| {
        let (a, y, x) = unpack(id);
        plus(wt(a), plus(weights[y], weights[x].map(|i| -i)))
    };
    for a in 0..9 {
        for y in 0..256usize {
            if y.count_ones() % 2 == 0 {
                continue;
            }
            for x in 0..256usize {
                if x.count_ones() % 2 == 1 {
                    continue;
                }
                let id = key(a, y, x);
                let w = weight(id);
                if if semi {
                    w == [1; 4]
                } else {
                    w.windows(2).all(|v| v[0] >= v[1]) && w[3] > 0
                } {
                    for r in &roots {
                        for (k, _) in r.apply(id) {
                            assert_eq!(weight(k), plus(w, plus(wt(r.i), wt(r.j))));
                        }
                    }
                    data.entry(w).or_default().push(id);
                }
            }
        }
    }
    let mut out = vec![];
    for (w, c) in data {
        let cols = null(&c, &roots);
        if !cols.is_empty() {
            out.push((w, cols));
        }
    }
    out
}
fn main() {
    for semi in [false, true] {
        for (w, c) in build(semi) {
            println!(
                "{w:?} candidates {} support {}",
                c.len(),
                c.iter().map(|v| v.len()).sum::<usize>()
            );
        }
    }
}
pub fn validate() {
    let mut n = 0;
    for (i, j) in [
        (1, 4),
        (3, 6),
        (5, 8),
        (3, 2),
        (5, 4),
        (7, 6),
        (1, 2),
        (3, 4),
        (5, 6),
        (7, 8),
    ] {
        let a = op(i, j);
        for x in 0..256 {
            for t in 0..16 {
                let mut diff = BTreeMap::<usize, i64>::new();
                let (u, c) = q(t, x);
                for &(k, z) in &a[u] {
                    *diff.entry(k).or_default() += c * lift(z);
                }
                for &(k, z) in &a[x] {
                    let (l, v) = q(t, k);
                    *diff.entry(l).or_default() -= v * lift(z);
                }
                for (b, u) in eigen(i) {
                    for (d, v) in eigen(j) {
                        if b == d {
                            continue;
                        } // Bivectors drop the scalar part of a nonorthogonal product.
                        let (s, w) = frame(b, d, t);
                        let (k, f) = q(s, x);
                        *diff.entry(k).or_default() -= 4 * u * v * w * f;
                    }
                }
                assert!(
                    diff.values().all(|&x| x == 0),
                    "{i},{j} x {x} t {t} diff {diff:?}"
                );
                n += 1;
            }
        }
    }
    let c = build(true);
    assert_eq!(c.len(), 1);
    assert_eq!(c[0].0, [1; 4]);
    assert_eq!(c[0].1.len(), 65);
    let cols = &c[0].1;
    let bound = cols
        .iter()
        .flat_map(|v| v.iter())
        .map(|k| k.1.abs())
        .max()
        .unwrap();
    println!("exact oscillator commutators {n}; 65 integer vectors with six zero root images; max coefficient {bound}");
}
