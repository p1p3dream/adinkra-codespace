use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    ops::{Add, Div, Mul, Neg, Sub},
};
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Q(i128, i128);
impl Q {
    fn n(mut a: i128, mut b: i128) -> Self {
        assert!(b != 0);
        if b < 0 {
            a = -a;
            b = -b
        };
        let (mut x, mut y) = (a.abs(), b);
        while y != 0 {
            (x, y) = (y, x % y);
        }
        Self(a / x, b / x)
    }
    fn i(x: i64) -> Self {
        Self(x as i128, 1)
    }
    fn m(self) -> i64 {
        assert_ne!(self.1 % P as i128, 0);
        m128(self.0.rem_euclid(P as i128) * i128::from(mp(self.1.rem_euclid(P as i128) as i64)))
    }
    fn zero(self) -> bool {
        self.0 == 0
    }
    fn unit(self) -> bool {
        self.0 % BASE as i128 != 0 && self.1 % BASE as i128 != 0
    }
}
impl Add for Q {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self::n(self.0 * b.1 + b.0 * self.1, self.1 * b.1)
    }
}
impl Sub for Q {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + (-b)
    }
}
impl Neg for Q {
    type Output = Self;
    fn neg(self) -> Self {
        Self(-self.0, self.1)
    }
}
impl Mul for Q {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self::n(self.0 * b.0, self.1 * b.1)
    }
}
impl Div for Q {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        assert!(b.unit(), "nonunit divisor {b:?}");
        Self::n(self.0 * b.1, self.1 * b.0)
    }
}
const O: Q = Q(0, 1);
const I: Q = Q(1, 1);
type V = BTreeMap<usize, Q>;
type M = BTreeMap<(usize, usize), Q>;
fn m128(x: i128) -> i64 {
    x.rem_euclid(i128::from(P)) as i64
}
fn mp(a: i64) -> i64 {
    let (mut r, mut nr, mut t, mut nt) = (i128::from(P), i128::from(a), 0i128, 1i128);
    while nr != 0 {
        let q = r / nr;
        (r, nr, t, nt) = (nr, r - q * nr, nt, t - q * nt);
    }
    assert_eq!(r, 1);
    m128(t)
}
fn add<K: Ord + Copy>(a: &mut BTreeMap<K, Q>, b: &BTreeMap<K, Q>, w: Q) {
    for (&k, &x) in b {
        let y = a.get(&k).copied().unwrap_or(O) + w * x;
        if y.zero() {
            a.remove(&k);
        } else {
            a.insert(k, y);
        }
    }
}
fn ab(a: &M, b: &M) -> M {
    let mut c = M::new();
    for (&(i, j), &x) in a {
        for (&(k, l), &y) in b.range((j, 0)..=(j, usize::MAX)) {
            assert_eq!(j, k);
            add(&mut c, &BTreeMap::from([((i, l), y)]), x);
        }
    }
    c
}
fn av(a: &M, b: &V) -> V {
    let mut c = V::new();
    for (&(i, j), &x) in a {
        if let Some(&v) = b.get(&j) {
            add(&mut c, &V::from([(i, v)]), x);
        }
    }
    c
}
fn plus(a: &M, b: &M, s: Q) -> M {
    let mut c = a.clone();
    add(&mut c, b, s);
    c
}
fn neg(a: &M) -> M {
    a.iter().map(|(&k, &v)| (k, -v)).collect()
}
fn h(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn pin(s: &str, w: &str) -> Vec<u8> {
    let b = fs::read(s).unwrap();
    assert_eq!(h(&b), w);
    b
}
#[derive(Default)]
struct E(BTreeMap<usize, (V, V)>, Vec<(usize, usize, Q)>);
impl E {
    fn build(&mut self, mut a: V, j: usize) -> bool {
        let mut u = V::from([(j, I)]);
        while let Some((&i, &c)) = a.first_key_value() {
            if let Some((v, w)) = self.0.get(&i) {
                add(&mut a, v, -c);
                add(&mut u, w, -c);
            } else {
                assert!(c.unit(), "nonunit pivot {i} {j} {c:?}");
                self.1.push((j, i, c));
                let z = I / c;
                self.0.insert(
                    i,
                    (
                        a.into_iter().map(|(k, v)| (k, v * z)).collect(),
                        u.into_iter().map(|(k, v)| (k, v * z)).collect(),
                    ),
                );
                return true;
            }
        }
        false
    }
    fn read(&self, mut a: V) -> V {
        let mut z = V::new();
        while let Some((&i, &c)) = a.first_key_value() {
            let (v, w) = self
                .0
                .get(&i)
                .unwrap_or_else(|| panic!("not tangent: {i} {a:?}"));
            add(&mut a, v, -c);
            add(&mut z, w, c);
        }
        z
    }
}
fn comp() -> (Vec<M>, E) {
    let sw = |i: usize| std::array::from_fn::<_, 4, _>(|a| 1 - 2 * ((i >> (3 - a)) & 1) as i32);
    let mut simple: Vec<M> = vec![];
    for lower in [false, true] {
        for r in 0..4 {
            let mut a = M::new();
            for i in 0..16 {
                let mut x = sw(i);
                x[r] += 2;
                if r < 3 {
                    x[r + 1] -= 2;
                }
                if let Some(j) = (0..16).find(|&j| sw(j) == x) {
                    a.insert(if lower { (i, j) } else { (j, i) }, I);
                }
            }
            simple.push(a);
        }
    }
    let mut basis = vec![];
    let mut e = E::default();
    let insert = |m: M, gs: &mut Vec<M>, e: &mut E| {
        let x = m.iter().map(|(&(i, j), &x)| (16 * i + j, x)).collect();
        if e.build(x, gs.len()) {
            gs.push(m);
        }
    };
    for z in &simple {
        insert(z.clone(), &mut basis, &mut e);
    }
    let mut i = 0;
    while i < basis.len() && basis.len() < 36 {
        for z in &simple {
            let b = plus(&ab(z, &basis[i]), &ab(&basis[i], z), -I);
            insert(b, &mut basis, &mut e);
        }
        i += 1;
    }
    assert_eq!(basis.len(), 36);
    (basis, e)
}
fn root_gamma(b: &[u8]) -> BTreeMap<(usize, usize, usize), M> {
    let mut g = vec![];
    for n in 0..11 {
        let mut a = M::new();
        for i in 0..32 {
            for j in 0..32 {
                let off = 72 + 2 * (n * 1024 + i * 32 + j);
                let v = i16::from_le_bytes(b[off..off + 2].try_into().unwrap()) as i64;
                if v != 0 {
                    a.insert((i, j), Q::i(2 * v));
                }
            }
        }
        g.push(a);
    }
    let mut f = vec![g[0].iter().map(|(&k, &v)| (k, v / Q::i(2))).collect::<M>()];
    for n in 2..6 {
        for s in [1, -1] {
            let a = plus(&g[n], &g[n + 5], Q::i(s))
                .into_iter()
                .map(|(k, v)| (k, v / Q::i(2)))
                .collect();
            f.push(a);
        }
    }
    let mut q = BTreeMap::new();
    for a in 0..9 {
        for b in a + 1..10 {
            for (n, x) in if b == 9 {
                vec![&g[1], &g[6]]
            } else {
                vec![&f[b]]
            }
            .into_iter()
            .enumerate()
            {
                q.insert(
                    (a, b, n),
                    ab(x, &f[a])
                        .into_iter()
                        .map(|(k, v)| (k, v / Q::i(2)))
                        .collect(),
                );
            }
        }
    }
    q
}
fn gamma(i: usize, w: usize, left: bool) -> Option<(usize, i64)> {
    let h = i.min(15 - i);
    let b = 1 << h;
    if (w & b != 0) != (i < 8) {
        return None;
    }
    let sg = |z: usize| if z.count_ones() % 2 == 0 { 1 } else { -1 };
    let mut x = sg(w & (b - 1));
    if i < 8 {
        x *= -2 * sg(h & 5);
        if left {
            x = -x;
        }
    }
    Some((w ^ b, x))
}
fn mvals(a: &V) -> Vec<[i64; 2]> {
    a.iter()
        .filter_map(|(&k, &q)| {
            let v = q.m();
            (v != 0).then_some([k as i64, v])
        })
        .collect()
}
fn met(i: usize) -> i64 {
    if (i & 5).count_ones() % 2 == 0 { 1 } else { -1 }
}
fn dual(i: usize) -> usize {
    i / 16 * 16 + 15 - i % 16
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let w = pin(
        &args[1],
        "7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1",
    );
    let tb: Value = serde_json::from_slice(&w).unwrap();
    let raw = pin(
        &args[2],
        "10f9d7ea72b31517f6dfdcb566b59ec0f99879360dd77a91624ac8ba00342ef2",
    );
    let gam = pin(
        &args[3],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    let mut root = BTreeMap::<(usize, usize, usize), M>::new();
    for l in std::str::from_utf8(&raw).unwrap().lines() {
        let v: Vec<i64> = l
            .split_ascii_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        assert_eq!(v.len(), 7);
        let q = Q::n(v[5] as i128, v[6] as i128);
        q.m();
        assert!(
            root.entry((v[0] as usize, v[1] as usize, v[2] as usize))
                .or_default()
                .insert((v[3] as usize, v[4] as usize), q)
                .is_none()
        );
    }
    assert_eq!(root, root_gamma(&gam));
    let (c, _b) = comp();
    let mut f: Vec<M> = c
        .iter()
        .map(|z| {
            z.iter()
                .flat_map(|(&(i, j), &v)| [((i, j), v), ((i + 16, j + 16), v)])
                .collect()
        })
        .collect();
    for u in [16, 0] {
        f.push((u..u + 16).map(|i| ((i, i), I)).collect());
    }
    let p: V = [0, 7, 24, 31].into_iter().map(|i| (i, I)).collect();
    let mut e = E::default();
    for (j, a) in f.iter().enumerate() {
        e.build(av(a, &p), j);
    }
    assert_eq!(e.0.len(), 23);
    let non: Vec<_> = (0..9)
        .map(|i| plus(&root[&(i, 9, 0)], &root[&(i, 9, 1)], I))
        .collect();
    assert_eq!(m128(i128::from(C) * i128::from(C)), P - 1);
    let mut actions = vec![];
    let mut primitive = vec![];
    let mut comp_rows = vec![];
    let ops: Vec<_> = non.iter().cloned().chain(f[..36].iter().map(neg)).collect();
    for (a, m) in ops.iter().enumerate() {
        let mut right: Vec<_> = m
            .iter()
            .map(|(&(j, i), &v)| {
                [
                    j as i64,
                    dual(i) as i64,
                    ((-v * Q::i(met(i)) / Q::i(4)).m()),
                ]
            })
            .collect();
        right.sort();
        let mut js = vec![];
        let mut ws = vec![];
        for j in 0..16 {
            let mut v = BTreeMap::<usize, i64>::new();
            for (&(x, i), &w) in m.range((j, 0)..=(j, 31)) {
                assert_eq!(x, j);
                let k = i % 16;
                let y = if i < 16 { 1 } else { C };
                let z = m128(
                    i128::from(v.get(&k).copied().unwrap_or(0))
                        + i128::from(w.m()) * i128::from(y) * if a < 9 { 1 } else { -1 },
                );
                if z == 0 {
                    v.remove(&k);
                } else {
                    v.insert(k, z);
                }
            }
            js.push(
                v.into_iter()
                    .map(|(i, v)| [i as i64, v])
                    .collect::<Vec<_>>(),
            );
        }
        if a >= 9 {
            for w in 0..256 {
                let mut v = V::new();
                for (&(j, i), &x) in m {
                    if i < 16 {
                        continue;
                    }
                    assert!(j >= 16);
                    if let Some((r, u)) = gamma(31 - i, w, true) {
                        if let Some((k, y)) = gamma(j - 16, r, true) {
                            add(
                                &mut v,
                                &V::from([(k, x)]),
                                Q::n((u * y * met(i)) as i128, 4),
                            );
                        }
                    }
                }
                ws.push(mvals(&v));
            }
        }
        actions.push(json!({"right":right,"w":ws,"j":js}));
    }
    for i in 0..32 {
        let mut row = vec![];
        for u in 0..256 {
            let (j, l, s) = if i < 16 {
                (i, true, -C)
            } else {
                (i - 16, false, 1)
            };
            let mut v = Vec::new();
            if let Some((k, _)) = gamma(15 - j, u, l) {
                let (p, x) = gamma(j, k, l).unwrap();
                assert_eq!(p, u);
                v.push([k as i64, (x * s).rem_euclid(P)]);
            }
            row.push(v);
        }
        primitive.push(row);
    }

    for a in 0..9 {
        // Archived labels o=0,1 have radical scaling shift +1,-1.
        let dir: [M; 2] = std::array::from_fn(|o| neg(&root[&(a, 9, o)]));
        let v: [V; 2] = std::array::from_fn(|o| av(&dir[o], &p));
        let co: [V; 2] = std::array::from_fn(|o| e.read(v[o].clone()));
        comp_rows.push(co.map(|v| mvals(&v)));
    }
    let (center, gate, weights) = center_gate(&root, &p);
    let out = json!({"q":P,"c":C,"center":center,"gate":gate,"weights":weights,"primitive":primitive,"actions":actions,"comp":comp_rows});
    if P == 65521 {
        for k in ["center", "gate", "weights", "primitive", "comp"] {
            assert_eq!(out[k], tb[k], "{k}");
        }
        for a in 0..45 {
            for k in ["j", "w", "right"] {
                if k == "right" {
                    let mut want: Vec<[i64; 3]> =
                        serde_json::from_value(tb["actions"][a][k].clone()).unwrap();
                    want.sort();
                    assert_eq!(out["actions"][a][k], json!(want));
                } else {
                    assert_eq!(out["actions"][a][k], tb["actions"][a][k]);
                }
            }
        }
    }
    println!("{out}");
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct QC(Q, Q);
impl QC {
    const ONE: Self = Self(I, O);
    const ZERO: Self = Self(O, O);
    const C: Self = Self(O, I);
    fn m(self) -> i64 {
        m128(i128::from(self.0.m()) + i128::from(C) * i128::from(self.1.m()))
    }
    fn inv(self) -> Self {
        let z = self.0 * self.0 + self.1 * self.1;
        assert!(self.m() != 0);
        Self(self.0 / z, -self.1 / z)
    }
    fn ci(v: i32) -> Self {
        [Self::ONE, Self::C, Self(-I, O), Self(O, -I)][v.rem_euclid(4) as usize]
    }
}
impl Add for QC {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self(self.0 + b.0, self.1 + b.1)
    }
}
impl Mul for QC {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self(self.0 * b.0 - self.1 * b.1, self.0 * b.1 + self.1 * b.0)
    }
}
fn addc(a: &mut BTreeMap<usize, QC>, b: &BTreeMap<usize, QC>, z: QC) {
    for (&k, &x) in b {
        let v = a.get(&k).copied().unwrap_or(QC::ZERO) + z * x;
        if v == QC::ZERO {
            a.remove(&k);
        } else {
            a.insert(k, v);
        }
    }
}
fn spin(a: &M, w: usize, left: bool, top: bool) -> V {
    let mut out = V::new();
    let k = if top { 0 } else { 16 };
    for (&(j, i), &v) in a {
        if i / 16 != k / 16 {
            continue;
        }
        assert_eq!(j / 16, i / 16);
        if let Some((r, x)) = gamma(15 - i % 16, w, left) {
            if let Some((s, y)) = gamma(j % 16, r, left) {
                let f = if left { 1 } else { -1 };
                add(
                    &mut out,
                    &V::from([(s, v)]),
                    Q::n((x * y * met(i) * f) as i128, 4),
                );
            }
        }
    }
    out
}
fn prim(i: usize, w: usize, left: bool) -> Option<(usize, i64)> {
    gamma(15 - i, w, left).map(|(v, _)| {
        let (k, x) = gamma(i, v, left).unwrap();
        assert_eq!(k, w);
        (v, x)
    })
}
fn right_primitive(a: &M, w: usize, left: bool) -> Q {
    let mut out = V::new();
    let k = if left { 0 } else { 16 };
    for (&(j, i), &v) in a {
        if i / 16 != k / 16 {
            continue;
        }
        assert_eq!(j / 16, i / 16);
        if let Some((r, x)) = prim(j % 16, w, left) {
            if let Some((s, y)) = prim(dual(i) % 16, r, left) {
                let f = if left { 1 } else { -1 };
                add(
                    &mut out,
                    &V::from([(s, v)]),
                    Q::n((x * y * met(i) * f) as i128, 4),
                );
            }
        }
    }
    assert!(out.keys().all(|&k| k == w));
    out.get(&w).copied().unwrap_or(O)
}
fn nproj(m: &[V], v: usize, s: i32) -> BTreeMap<usize, QC> {
    let mut out = BTreeMap::new();
    for i in -4..=4 {
        let mut z = BTreeMap::from([(v, QC::ONE)]);
        let mut d = QC::ONE;
        for j in -4..=4 {
            if i == j {
                continue;
            }
            let mut t = BTreeMap::new();
            for (&k, &v) in &z {
                let x: BTreeMap<_, _> = m[k].iter().map(|(&p, &y)| (p, QC(y, O))).collect();
                addc(&mut t, &x, v);
            }
            addc(&mut t, &z, QC(O, Q::n(-j as i128, 2)));
            z = t;
            d = d * QC(O, Q::n((i - j) as i128, 2));
        }
        addc(&mut out, &z, QC::ci(s * i) * d.inv());
    }
    out
}
fn center_gate(root: &BTreeMap<(usize, usize, usize), M>, p: &V) -> (Value, Value, Value) {
    let mut center = vec![vec![]; 4];
    let mut gate = vec![vec![vec![]; 4]; 4];
    let mut a = root[&(2, 4, 0)].clone();
    a.values_mut().for_each(|x| *x = *x * Q::i(2));
    let mut b = root[&(6, 8, 0)].clone();
    b.values_mut().for_each(|x| *x = *x * Q::i(2));
    let uu = ab(&a, &b);
    assert_eq!(ab(&uu, &uu), (0..32).map(|i| ((i, i), I)).collect::<M>());
    assert_eq!(
        av(&uu, p),
        [8, 15, 16, 23].into_iter().map(|i| (i, I)).collect()
    );
    for j in 0..16 {
        let r: Vec<_> = uu
            .iter()
            .filter(|((i, _), _)| *i == j)
            .map(|(&(i, k), &x)| {
                assert_eq!(i, j);
                assert!(k < 16);
                [k as i64, x.m()]
            })
            .collect();
        assert_eq!(r.len(), 1);
        center[0].push(r[0]);
    }
    for (left, copies) in [(true, vec![1, 3]), (false, vec![2])] {
        let ma: Vec<_> = (0..256)
            .map(|w| spin(&root[&(2, 4, 0)], w, left, false))
            .collect();
        let mb: Vec<_> = (0..256)
            .map(|w| spin(&root[&(6, 8, 0)], w, left, false))
            .collect();
        for w in 0..256 {
            let z = nproj(&mb, w, -1);
            let mut y = BTreeMap::new();
            for (k, v) in z {
                addc(&mut y, &nproj(&ma, k, -1), v);
            }
            assert_eq!(y.len(), 1);
            let (&k, &x) = y.first_key_value().unwrap();
            for &i in &copies {
                center[i].push([k as i64, if i == 3 { x.m() } else { x.inv().m() }]);
            }
        }
    }
    let hh: Vec<_> = (0..4).map(|i| &root[&(2 * i + 1, 2 * i + 2, 0)]).collect();
    for (i, a) in hh.iter().enumerate() {
        assert!(a.keys().all(|&(j, k)| j == k));
        for w in 0..256 {
            let x = spin(a, w, true, false);
            assert!(x.keys().all(|&k| k == w));
            gate[0][i].push(x.get(&w).copied().unwrap_or(O).m());
            let tl = right_primitive(a, w, true);
            let ru = right_primitive(a, w, false);
            let r0 = right_primitive(a, 0, false);
            gate[1][i].push((tl + r0).m());
            gate[2][i].push((ru - r0).m());
        }
        for j in 0..16 {
            gate[3][i].push(a.get(&(j, j)).copied().unwrap_or(O).m());
        }
    }
    let pt = [0, 7, 24, 31];
    let mut ww = [const { BTreeSet::<[i64; 4]>::new() }; 5];
    for i in 0..4 {
        for j in i..4 {
            for k in j..4 {
                for l in k..4 {
                    let m = [pt[i], pt[j], pt[k], pt[l]];
                    let r = m.iter().filter(|&&k| k < 16).count();
                    let z = std::array::from_fn(|i| {
                        (-m.iter()
                            .fold(O, |acc, &j| acc + hh[i].get(&(j, j)).copied().unwrap_or(O)))
                        .m()
                    });
                    ww[r].insert(z);
                }
            }
        }
    }
    (json!(center), json!(gate), json!(ww))
}
