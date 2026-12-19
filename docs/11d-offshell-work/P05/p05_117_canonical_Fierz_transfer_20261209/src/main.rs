use serde_json::json;
use std::ops::{Add, Mul, Neg};
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct G(i64, i64, i64);
const Z: G = G(0, 0, 1);
const U: G = G(1, 0, 1);
fn gcd(mut a: i64, mut b: i64) -> i64 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a
}
impl G {
    fn n(a: i64, b: i64, d: i64) -> Self {
        let q = gcd(gcd(a, b), d) * d.signum();
        G(a / q, b / q, d / q)
    }
    fn r(x: i64) -> Self {
        G(x, 0, 1)
    }
    fn ser(self) -> [i64; 3] {
        [self.0, self.1, self.2]
    }
}
impl Add for G {
    type Output = Self;
    fn add(self, x: Self) -> Self {
        G::n(
            self.0 * x.2 + x.0 * self.2,
            self.1 * x.2 + x.1 * self.2,
            self.2 * x.2,
        )
    }
}
impl Mul for G {
    type Output = Self;
    fn mul(self, x: Self) -> Self {
        G::n(
            self.0 * x.0 - self.1 * x.1,
            self.0 * x.1 + self.1 * x.0,
            self.2 * x.2,
        )
    }
}
impl Neg for G {
    type Output = Self;
    fn neg(self) -> Self {
        G(-self.0, -self.1, self.2)
    }
}
type Mat = [[G; 8]; 8];
fn mul(a: Mat, b: Mat) -> Mat {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| (0..8).map(|k| a[i][k] * b[k][j]).fold(Z, |a, b| a + b))
    })
}
fn plus(a: Mat, b: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j]))
}
fn sgn(n: usize) -> i64 {
    if n % 2 == 0 { 1 } else { -1 }
}
fn op(i: usize, h: i64, dual: bool, par: usize) -> Mat {
    let mut z = [[Z; 8]; 8];
    let k = if dual { 1 - i } else { i };
    let j = 1 - k;
    let fac = if dual { G::n(1, 0, 4 * h) } else { U };
    let cf = if dual { -1 } else { 1 };
    for w in 0..2 {
        for m in 0..4 {
            let u = 4 * w + m;
            if m >> k & 1 == 0 {
                z[4 * w + (m ^ (1 << k))][u] = z[4 * w + (m ^ (1 << k))][u]
                    + fac * G::r(sgn(w + par + (m & ((1 << k) - 1)).count_ones() as usize));
            }
            if m >> j & 1 == 1 {
                z[4 * w + (m ^ (1 << j))][u] = z[4 * w + (m ^ (1 << j))][u]
                    + fac * G::r(h * sgn(w + par + (m & ((1 << j) - 1)).count_ones() as usize));
            }
            if (w == 1) == (k == 0) {
                z[4 * (w ^ 1) + m][u] =
                    z[4 * (w ^ 1) + m][u] + fac * G::n(0, cf * if k == 0 { 2 * h } else { 1 }, 1);
            }
        }
    }
    z
}
fn fold(n: usize, m: usize) -> usize {
    (0..n)
        .map(|i| (((m >> i) ^ (m >> (2 * n - 1 - i))) & 1) << i)
        .sum()
}
fn interleave(n: usize, m: usize) -> usize {
    (0..n)
        .map(|i| {
            ((m >> (2 * n - 1 - i)) & 1)
                * (i + 1..n)
                    .map(|j| ((m >> j) & 1) + ((m >> (2 * n - 1 - j)) & 1))
                    .sum::<usize>()
        })
        .sum()
}
fn chi(n: usize, w: usize, m: usize, u: usize) -> i64 {
    let a = fold(n, m);
    sgn(interleave(n, m)
        + u * m.count_ones() as usize
        + (0..n)
            .map(|i| ((a >> i) & 1) * ((w >> (i + 1)).count_ones() as usize))
            .sum::<usize>())
}
fn norm_g(n: usize, i: usize, h: i64, w: usize) -> Option<(usize, i64)> {
    let j = i.min(2 * n - 1 - i);
    let o = w >> j & 1;
    if (o == 1) != (i < n) {
        return None;
    }
    Some((
        w ^ (1 << j),
        sgn((w & ((1 << j) - 1)).count_ones() as usize) * if i < n { 2 * h } else { 1 },
    ))
}
fn global_atom(
    n: usize,
    i: usize,
    h: i64,
    w: usize,
    m: usize,
    u: usize,
    dual: bool,
) -> std::collections::BTreeMap<(usize, usize), G> {
    let mut a = std::collections::BTreeMap::new();
    let k = if dual { 2 * n - 1 - i } else { i };
    let j = 2 * n - 1 - k;
    let fac = if dual { G::n(1, 0, 4 * h) } else { U };
    let cf = if dual { -1 } else { 1 };
    if m >> k & 1 == 0 {
        a.insert(
            (w, m ^ (1 << k)),
            fac * G::r(sgn(w.count_ones() as usize
                + u
                + (m & ((1 << k) - 1)).count_ones() as usize)),
        );
    }
    if m >> j & 1 == 1 {
        a.insert(
            (w, m ^ (1 << j)),
            fac * G::r(
                h * sgn(w.count_ones() as usize + u + (m & ((1 << j) - 1)).count_ones() as usize),
            ),
        );
    }
    if let Some((v, s)) = norm_g(n, k, h, w) {
        a.insert((v, m), fac * G::n(0, cf * s, 1));
    }
    a
}
fn flip_pair(n: usize, m: usize, i: usize, z: usize) -> usize {
    let j = 2 * n - 1 - i;
    let m = m & !(1 << i | 1 << j);
    m | ((z & 1) << i) | ((z >> 1) << j)
}
fn tensor_checks() -> usize {
    let mut checks = 0;
    for n in 1usize..=4 {
        for w in 0..1usize << n {
            for m in 0..1usize << (2 * n) {
                for u in 0..2 {
                    for i in 0..2 * n {
                        let j = i.min(2 * n - 1 - i);
                        let h = sgn((j & 5).count_ones() as usize);
                        let a = (m >> j & 1) | ((m >> (2 * n - 1 - j) & 1) << 1);
                        let o = w >> j & 1;
                        let z = fold(n, m) ^ w;
                        let sg = sgn((z & ((1 << j) - 1)).count_ones() as usize);
                        for dual in [false, true] {
                            let mut got = global_atom(n, i, h, w, m, u, dual);
                            for (&(v, m2), c) in got.iter_mut() {
                                *c = *c * G::r(chi(n, w, m, u) * chi(n, v, m2, u));
                            }
                            let t = op(if i < n { 0 } else { 1 }, h, dual, 0);
                            let mut exp = std::collections::BTreeMap::new();
                            for v in 0..8 {
                                let x = t[v][4 * o + a] * G::r(sg);
                                if x != Z {
                                    exp.insert(
                                        (
                                            (w & !(1 << j)) | ((v / 4) << j),
                                            flip_pair(n, m, j, v % 4),
                                        ),
                                        x,
                                    );
                                }
                            }
                            assert_eq!(got, exp, "tensor sign n={n} w={w} m={m} u={u} i={i}");
                            checks += 1;
                        }
                    }
                }
            }
        }
    }
    checks
}
fn part(h: i64) -> Mat {
    let c = [op(0, h, false, 0), op(1, h, false, 0)];
    let b = [op(0, h, true, 0), op(1, h, true, 0)];
    mul(mul(b[1], c[1]), mul(b[0], c[0]))
}
fn rsign(n: usize, m: usize) -> i64 {
    let r = (0..2 * n)
        .map(|j| (1 ^ ((m >> (2 * n - 1 - j)) & 1)) << j)
        .sum::<usize>();
    let mut q = sgn(interleave(n, m) + interleave(n, r));
    for i in 0..n {
        let a = m >> i & 1;
        let b = m >> (2 * n - 1 - i) & 1;
        let h = sgn((i & 5).count_ones() as usize);
        q *= match (a, b) {
            (0, 0) | (1, 1) => -h,
            (1, 0) => -1,
            (0, 1) => 1,
            _ => unreachable!(),
        };
    }
    q
}
fn transfer_checks() -> usize {
    let mut checks = 0;
    for n in [2usize, 4] {
        let pa = (0..n)
            .map(|i| part(sgn((i & 5).count_ones() as usize)))
            .collect::<Vec<_>>();
        for t in 0..1usize << n {
            for m in 0..1usize << (2 * n) {
                for m2 in 0..1usize << (2 * n) {
                    if fold(n, m2) != fold(n, m) {
                        continue;
                    }
                    let r = (0..2 * n)
                        .map(|j| (1 ^ ((m >> (2 * n - 1 - j)) & 1)) << j)
                        .sum::<usize>();
                    let mut z = Z;
                    for f in 0..1usize << n {
                        if f.count_ones() % 2 == 0 {
                            continue;
                        }
                        let pre = t ^ f;
                        let mut s = U;
                        for i in 0..n {
                            let a = (m >> i & 1) | ((m >> (2 * n - 1 - i) & 1) << 1);
                            let b = (m2 >> i & 1) | ((m2 >> (2 * n - 1 - i) & 1) << 1);
                            let p = pre >> i & 1;
                            s = s * pa[i][4 * p + a][4 * p + b];
                        }
                        z = z + s;
                    }
                    z = z * G::r(-(1i64 << (n + 1)) * sgn(interleave(n, m) + interleave(n, m2)));
                    let want = -(i64::from(m == m2))
                        + i64::from(m2 == r) * sgn(t.count_ones() as usize) * rsign(n, m);
                    assert_eq!(z, G::r(want));
                    assert_eq!(rsign(n, m) * rsign(n, r), 1);
                    checks += 1;
                }
            }
        }
    }
    checks
}
fn main() {
    let mut cases = vec![];
    for h in [-1, 1] {
        for par in 0..2 {
            let c = [op(0, h, false, par), op(1, h, false, par)];
            let b = [op(0, h, true, par), op(1, h, true, par)];
            for i in 0..2 {
                for j in 0..2 {
                    let get = |x: G| {
                        std::array::from_fn(|i| std::array::from_fn(|j| if i == j { x } else { Z }))
                    };
                    assert_eq!(plus(mul(c[i], c[j]), mul(c[j], c[i])), get(Z));
                    assert_eq!(
                        plus(mul(b[i], c[j]), mul(c[j], b[i])),
                        get(if i == j { U } else { Z })
                    );
                }
            }
            let p = mul(mul(b[1], c[1]), mul(b[0], c[0]));
            assert_eq!(mul(p, p), p);
            let mut sectors = vec![];
            for z in 0..2 {
                let idx = |m: usize| 4 * (z ^ (m.count_ones() as usize % 2)) + m;
                let d = p[idx(0)][idx(0)];
                assert_eq!(d, G(1, 0, 4));
                let ket = (0..4)
                    .map(|m| p[idx(m)][idx(0)] * G::r(4))
                    .collect::<Vec<_>>();
                let bra = (0..4).map(|m| p[idx(0)][idx(m)]).collect::<Vec<_>>();
                for m in 0..4 {
                    for q in 0..4 {
                        assert_eq!(p[idx(m)][idx(q)], ket[m] * bra[q]);
                        assert_eq!(p[idx(m)][idx(q) ^ 4], Z);
                    }
                }
                sectors.push(json!({"z":z,"ket":ket.iter().map(|v|v.ser()).collect::<Vec<_>>(),"bra":bra.iter().map(|v|v.ser()).collect::<Vec<_>>() }));
            }
            cases.push(json!({"h":h,"right_parity":par,"sectors":sectors}));
        }
    }
    println!(
        "{}",
        json!({"schema":"p05-literal-one-pair-CAR-and-vacuum-transfer-v1","basis":"index=4*left occupancy+pair dual mask; ket order 00,10,01,11 (lo bit first)","cases":cases,"global_to_pair_elementary_checks":tensor_checks(),"synthetic_diagonal_transfer_cells":transfer_checks(),"seed_reads":0})
    );
}
