use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap as Map, BTreeSet as Set},
    fs,
    ops::{Add, Div, Mul, Neg, Sub},
};
const P: i128 = 65521;
#[derive(Clone, Copy, Eq, PartialEq, Debug)]
struct Q(i128, i128);
const I: Q = Q(1, 1);
const O: Q = Q(0, 1);
impl Q {
    fn n(mut a: i128, mut b: i128) -> Self {
        assert!(b != 0);
        if b < 0 {
            (a, b) = (-a, -b);
        }
        let (mut x, mut y) = (a.abs(), b);
        while y != 0 {
            (x, y) = (y, x % y);
        }
        Self(a / x, b / x)
    }
    fn a(a: i128) -> Self {
        Self(a, 1)
    }
    fn unit(self) -> bool {
        self.0 % P != 0 && self.1 % P != 0
    }
    fn ser(self) -> [String; 2] {
        [self.0.to_string(), self.1.to_string()]
    }
}
fn gcd(mut a:i128,mut b:i128)->i128 { a=a.abs();b=b.abs();while b!=0 {(a,b)=(b,a%b);}a }
impl Add for Q {
    type Output = Self;
    fn add(self, x: Self) -> Self {
        let g=gcd(self.1,x.1);
        let p=self.1/g; let q=x.1/g;
        let z=self.0*q + x.0*p; let h=gcd(z,g);
        Self(z/h, p*(x.1/h))
    }
}
impl Sub for Q {
    type Output = Self;
    fn sub(self, x: Self) -> Self {
        self + (-x)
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
    fn mul(self, x: Self) -> Self {
        let a=gcd(self.0,x.1); let b=gcd(x.0,self.1);
        Self::n((self.0/a)*(x.0/b),(self.1/b)*(x.1/a))
    }
}
impl Div for Q {
    type Output = Self;
    fn div(self, x: Self) -> Self {
        assert!(x.unit(), "nonunit divisor {x:?}");
        self * Self::n(x.1,x.0)
    }
}
fn put<T: Ord>(z: &mut Map<T, Q>, k: T, v: Q) {
    let x = z.get(&k).copied().unwrap_or(O) + v;
    if x == O {
        z.remove(&k);
    } else {
        z.insert(k, x);
    }
}
fn add<T: Ord + Copy>(z: &mut Map<T, Q>, a: &Map<T, Q>, v: Q) {
    for (&k, &x) in a {
        put(z, k, x * v);
    }
}
type W = [i32; 5];
type Site = [usize; 5];
type Src = [usize; 3];
type Row = Map<usize, Q>;
fn sw(s: usize) -> W {
    std::array::from_fn(|i| 1 - 2 * ((s >> i) & 1) as i32)
}
fn vw(v: usize) -> W {
    if v == 10 {
        [0; 5]
    } else {
        std::array::from_fn(|i| {
            if v % 5 == i {
                if v < 5 { 2 } else { -2 }
            } else {
                0
            }
        })
    }
}
fn tw(a: Site) -> W {
    let [i, j, v, w, s] = a;
    std::array::from_fn(|k| sw(i)[k] + sw(j)[k] + vw(v)[k] + vw(w)[k] + sw(s)[k])
}
fn suw([a, b, s]: Src) -> W {
    std::array::from_fn(|i| vw(a)[i] + vw(b)[i] + sw(s)[i])
}
fn dual(v: usize) -> usize {
    (v + 5) % 10
}
fn sign(n: u32) -> Q {
    Q::a(if n % 2 == 0 { 1 } else { -1 })
}
fn gamma(v: usize, s: usize) -> Option<(usize, Q)> {
    let j = v % 5;
    let b = 1 << j;
    if (s & b != 0) != (v < 5) {
        return None;
    }
    Some((
        s ^ b,
        sign((s & (b - 1)).count_ones()) * Q::a(if v < 5 { 1 } else { 2 }),
    ))
}
fn rs(v: usize, e: usize, f: usize) -> Option<(usize, Q)> {
    if v == dual(f) {
        Some((e, I))
    } else if v == dual(e) {
        Some((f, -I))
    } else {
        None
    }
}
fn ss(s: usize, e: usize, f: usize) -> Option<(usize, Q)> {
    let (v, b) = gamma(f, s)?;
    let (u, a) = gamma(e, v)?;
    Some((u, a * b / Q::a(2)))
}
fn wedge(a: usize, b: usize) -> Option<(usize, usize, Q)> {
    if a == b {
        None
    } else if a < b {
        Some((a, b, I))
    } else {
        Some((b, a, -I))
    }
}
fn root(i: usize, up: bool) -> (usize, usize) {
    let r = if i < 4 { (i, i + 1 + 5) } else { (3, 4) };
    if up { r } else { (dual(r.1), dual(r.0)) }
}
fn roota(k: Site, i: usize, up: bool) -> Map<Site, Q> {
    let [a, b, v, w, s] = k;
    let (e, f) = root(i, up);
    let mut z = Map::new();
    if let Some((x, g)) = ss(a, e, f) {
        if let Some((l, m, t)) = wedge(x, b) {
            put(&mut z, [l, m, v, w, s], g * t);
        }
    }
    if let Some((x, g)) = ss(b, e, f) {
        if let Some((l, m, t)) = wedge(a, x) {
            put(&mut z, [l, m, v, w, s], g * t);
        }
    }
    if let Some((x, g)) = rs(v, e, f) {
        if let Some((l, m, t)) = wedge(x, w) {
            put(&mut z, [a, b, l, m, s], g * t);
        }
    }
    if let Some((x, g)) = rs(w, e, f) {
        if let Some((l, m, t)) = wedge(v, x) {
            put(&mut z, [a, b, l, m, s], g * t);
        }
    }
    if let Some((x, g)) = ss(s, e, f) {
        put(&mut z, [a, b, v, w, x], g);
    }
    z
}
fn roots([v, w, s]: Src, i: usize, up: bool) -> Map<Src, Q> {
    let (e, f) = root(i, up);
    let mut z = Map::new();
    if let Some((x, g)) = rs(v, e, f) {
        if let Some((l, m, t)) = wedge(x, w) {
            put(&mut z, [l, m, s], g * t);
        }
    }
    if w < 10 {
        if let Some((x, g)) = rs(w, e, f) {
            if let Some((l, m, t)) = wedge(v, x) {
                put(&mut z, [l, m, s], g * t);
            }
        }
    }
    if let Some((x, g)) = ss(s, e, f) {
        put(&mut z, [v, w, x], g);
    }
    z
}
fn tr([v, w, s]: Src) -> Map<(usize, usize), Q> {
    let mut z = Map::new();
    if let Some((a, x)) = gamma(v, s) {
        put(&mut z, (w, a), x);
    }
    if w < 10 {
        if let Some((a, x)) = gamma(w, s) {
            put(&mut z, (v, a), -x);
        }
    }
    z
}
fn h(a: &[u8]) -> String {
    format!("{:x}", Sha256::digest(a))
}
#[derive(Default)]
struct Ker {
    rows: Map<usize, Row>,
    pivots: Vec<(usize, Q)>,
}
impl Ker {
    fn insert(&mut self, mut z: Row) {
        while let Some((&k, &v)) = z.first_key_value() {
            if let Some(x) = self.rows.get(&k) {
                add(&mut z, x, -v);
            } else {
                assert!(v.unit());
                self.pivots.push((k, v));
                let w = I / v;
                z.values_mut().for_each(|a| *a = *a * w);
                self.rows.insert(k, z);
                return;
            }
        }
    }
    fn null(&self, n: usize) -> Vec<Row> {
        (0..n)
            .filter(|i| !self.rows.contains_key(i))
            .map(|i| {
                let mut z = Map::from([(i, I)]);
                for (&j, r) in self.rows.iter().rev() {
                    let v = r
                        .iter()
                        .filter(|(k, _)| **k != j)
                        .fold(O, |a, (k, x)| a + *x * z.get(k).copied().unwrap_or(O));
                    if v != O {
                        z.insert(j, -v);
                    }
                }
                z
            })
            .collect()
    }
}
fn rows(cp: u32, gp: u32, w: W) -> (Vec<Site>, Vec<Row>) {
    let mut keys = vec![];
    let s: Vec<_> = (0..32usize).filter(|i| i.count_ones() % 2 == cp).collect();
    for (n, &a) in s.iter().enumerate() {
        for &b in &s[n + 1..] {
            for v in 0..10 {
                for u in v + 1..10 {
                    for c in 0..32usize {
                        let k = [a, b, v, u, c];
                        if c.count_ones() % 2 == gp && tw(k) == w {
                            keys.push(k);
                        }
                    }
                }
            }
        }
    }
    let mut z = Map::<(usize, Site), Row>::new();
    for (i, &k) in keys.iter().enumerate() {
        let [a, b, v, w, s] = k;
        for ((x, y), q) in tr([v, w, s]) {
            put(z.entry((0, [a, b, x, 0, y])).or_default(), i, q);
        }
        for j in 0..5 {
            for (x, q) in roota(k, j, true) {
                put(z.entry((j + 1, x)).or_default(), i, q);
            }
        }
    }
    (keys, z.into_values().collect())
}
#[derive(Default)]
struct Pb {
    pivs: Map<Src, (Map<Src, Q>, Map<Vec<usize>, Q>)>,
}
impl Pb {
    fn insert(&mut self, mut a: Map<Src, Q>, mut s: Map<Vec<usize>, Q>) -> bool {
        while let Some((&k, &x)) = a.first_key_value() {
            if let Some((p, t)) = self.pivs.get(&k) {
                add(&mut a, p, -x);
                addw(&mut s, t, -x);
            } else {
                let z = I / x;
                a.values_mut().for_each(|x| *x = *x * z);
                s.values_mut().for_each(|x| *x = *x * z);
                self.pivs.insert(k, (a, s));
                return true;
            }
        }
        false
    }
    fn read(&self, mut a: Map<Src, Q>) -> Map<Vec<usize>, Q> {
        let mut z = Map::new();
        while let Some((&k, &x)) = a.first_key_value() {
            let (p, t) = self.pivs.get(&k).expect("probe outside source PBW span");
            add(&mut a, p, -x);
            addw(&mut z, t, x);
        }
        z
    }
}
fn addw(z: &mut Map<Vec<usize>, Q>, p: &Map<Vec<usize>, Q>, x: Q) {
    for (k, v) in p {
        put(z, k.clone(), *v * x);
    }
}
fn below(high: W, low: W) -> bool {
    let ds: Vec<_> = high
        .iter()
        .zip(low)
        .map(|(x, y)| {
            assert_eq!((*x - y) % 2, 0);
            (*x - y) / 2
        })
        .collect();
    let a = ds[0];
    let b = ds[1] + a;
    let c = ds[2] + b;
    let d = ds[3] + c - ds[4];
    let e = ds[3] + c + ds[4];
    a >= 0 && b >= 0 && c >= 0 && d >= 0 && e >= 0 && d % 2 == 0 && e % 2 == 0
}
fn pab(src: Map<Src, Q>, top: Src) -> Map<Vec<usize>, Q> {
    let mut todo = std::collections::VecDeque::new();
    let demand: Set<_> = src.keys().map(|&a| suw(a)).collect();
    assert!(demand.iter().all(|&q| below(suw(top), q)));
    todo.push_back((suw(top), Map::from([(top, I)]), Vec::new()));
    let mut bags = Map::<W, Pb>::new();
    while let Some((w, v, word)) = todo.pop_front() {
        if !bags
            .entry(w)
            .or_default()
            .insert(v.clone(), Map::from([(word.clone(), I)]))
        {
            continue;
        }
        for i in 0..5 {
            let mut q = Map::new();
            for (&k, &x) in &v {
                add(&mut q, &roots(k, i, false), x);
            }
            let Some((&k, _)) = q.first_key_value() else {
                continue;
            };
            let a = suw(k);
            assert!(q.keys().all(|&j| suw(j) == a));
            if demand.iter().any(|&l| below(a, l)) {
                let mut b = word.clone();
                b.push(i);
                todo.push_back((a, q, b));
            }
        }
    }
    let mut spl = Map::<W, Map<Src, Q>>::new();
    for (k, x) in src {
        spl.entry(suw(k)).or_default().insert(k, x);
    }
    let mut out = Map::new();
    for (w, z) in spl {
        addw(&mut out, &bags[&w].read(z), I);
    }
    out
}
fn eval(v: &Map<Site, Q>, pb: &Map<Vec<usize>, Q>) -> Map<Site, Q> {
    let mut out = Map::new();
    for (word, &c) in pb {
        let mut a = v.clone();
        for &i in word {
            let mut b = Map::new();
            for (&k, &x) in &a {
                add(&mut b, &roota(k, i, false), x);
            }
            a = b;
        }
        add(&mut out, &a, c);
    }
    out
}
fn src_apply(d: &Map<Vec<usize>, Q>, top: Src) -> Map<Src, Q> {
    let mut z = Map::new();
    for (word, &x) in d {
        let mut a = Map::from([(top, I)]);
        for &i in word {
            let mut b = Map::new();
            for (&s, &c) in &a {
                add(&mut b, &roots(s, i, false), c);
            }
            a = b;
        }
        add(&mut z, &a, x);
    }
    z
}
fn projection(kind: usize, chi: u32) -> (Src, Map<Src, Q>) {
    let a = if chi == 0 { 0 } else { 16 };
    let za = if chi == 0 { 1 } else { 2 };
    // x1 tensor (|0>+2|5>) is in ker Gamma(ell), with Gamma(p)=2c*chirality.
    if kind == 144 {
        return ([0, 10, a], Map::from([([0, 10, a], Q::n(-za, 4))]));
    }
    let mut beta = Map::new();
    for (v, n) in [(4, 1), (9, -2)] {
        let (l, m, x) = wedge(v, 0).unwrap();
        put(&mut beta, [l, m, a], x * Q::n(n * za, 4));
    }
    let a2 = 16 ^ a;
    let za2 = if chi == 0 { 2 } else { 1 };
    let ch = if chi == 0 { -1 } else { 1 };
    // beta of the opposite 144 chirality, divided by c (which is nonzero).
    for i in 0..10 {
        if let Some((d, g)) = gamma(dual(i), a2) {
            if let Some((l, m, x)) = wedge(i, 0) {
                put(&mut beta, [l, m, d], g * x * Q::n(-za2 * ch, 16));
            }
        }
    }
    let mut tr0 = Map::new();
    for (&k, &v) in &beta {
        add(&mut tr0, &tr(k), v);
    }
    assert!(tr0.is_empty(), "560 trace {tr0:?}");
    ([0, 1, a], beta)
}
fn ser<const N: usize>(a: &Map<[usize; N], Q>) -> Value {
    json!(
        a.iter()
            .map(|(k, v)| json!([k.as_slice(), v.ser()]))
            .collect::<Vec<_>>()
    )
}
fn ar_char(path: &str) -> (String, Map<(u32, u32, W), usize>) {
    let a = fs::read(path).unwrap();
    let mut out = Map::new();
    for x in std::str::from_utf8(&a)
        .unwrap()
        .lines()
        .filter(|x| x.starts_with("1408 Fock"))
    {
        let pre = x.split_ascii_whitespace().nth(1).unwrap().as_bytes();
        let cp = (pre[4] - b'0') as u32;
        let gp = (pre[10] - b'0') as u32;
        let b = x[x.find('[').unwrap()..]
            .split_once(']')
            .unwrap()
            .0
            .to_string()
            + "]";
        let w: W = serde_json::from_str(&b).unwrap();
        let (_, f) = x.split_once(" grades ").unwrap();
        let t: Vec<usize> = serde_json::from_str(f).unwrap();
        assert_eq!(t.len(), 17);
        assert!(out.insert((cp, gp, w), t[2]).is_none());
    }
    assert_eq!(out.len(), 16);
    (h(&a), out)
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    let (ch_sha, ch) = ar_char(&a[1]);
    let mut results = vec![];
    let mut evaldata = vec![];
    for kind in [560, 144] {
        for chi in 0..2 {
            let (top, p) = projection(kind, chi);
            assert!((0..5).all(|j| roots(top, j, true).is_empty()));
            let pb = pab(p.clone(), top);
            assert_eq!(src_apply(&pb, top), p);
            let wt = suw(top);
            evaldata.push(json!({"kind":kind,"chirality":chi,"highest":top,"weight":wt,"compact_probe":ser(&p),"multiply_by_c_after":kind==560,"lowering_words":pb.iter().map(|(w,v)|json!([w,v.ser()])).collect::<Vec<_>>() }));
            for cp in 0..2 {
                for gp in 0..2 {
                    let (keys, eq) = rows(cp, gp, wt);
                    let mut ker = Ker::default();
                    for z in &eq {
                        ker.insert(z.clone());
                    }
                    let v = ker.null(keys.len());
                    assert_eq!(v.len(), ch[&(cp, gp, wt)]);
                    let mut cols = vec![];
                    for x in &v {
                        assert!(eq.iter().all(|r| {
                            r.iter()
                                .fold(O, |a, (i, b)| a + *b * x.get(i).copied().unwrap_or(O))
                                == O
                        }));
                        let lit: Map<Site, Q> = x.iter().map(|(&i, &v)| (keys[i], v)).collect();
                        let z = eval(&lit, &pb);
                        assert!(!z.is_empty());
                        // Lowering stays in the gamma kernel and the target compact isotypic sector.
                        let mut tt = Map::new();
                        for (&[q0, q1, t, u, s], &c) in &z {
                            for ((k, l), y) in tr([t, u, s]) {
                                put(&mut tt, (q0, q1, k, l), c * y);
                            }
                        }
                        assert!(tt.is_empty());
                        assert!(z.values().chain(lit.values()).all(|q| q.1 % P != 0));
                        cols.push(json!({"highest_frame":ser(&lit),"vstar_frame_without_common_c":ser(&z),"highest_support":lit.len(),"vstar_support":z.len()}));
                    }
                    results.push(json!({"charge_chirality":cp,"geometric_chirality":gp,"source_kind":kind,"source_chirality":chi,"weight":wt,"columns":keys.len(),"equations":eq.len(),"rank":ker.rows.len(),"nullity":v.len(),"archived_character_degree2":ch[&(cp,gp,wt)],"pivots":ker.pivots.iter().map(|(i,x)|json!([i,x.ser()])).collect::<Vec<_>>(),"frame":cols}));
                }
            }
        }
    }
    let bridges = [bridge(0), bridge(1)];
    let native = native_pairs(&a[2], &bridges);
    println!("{}",serde_json::to_string_pretty(&json!({"scope":"exact split Spin10 exterior j=2 source algebra, no seed or physical","archive_character_sha":ch_sha,"prime_for_unit_check":P,"degree":2,"proof_cases":results,"probe_expansions":evaldata,"charge_pair_to_vector_triple":bridges,"native_charge_conversion":native})).unwrap());
}
type C2 = [usize; 2];
fn crow([a, b]: C2, i: usize, up: bool) -> Map<C2, Q> {
    let (e, f) = root(i, up);
    let mut z = Map::new();
    if let Some((x, h)) = ss(a, e, f) {
        if let Some((p, q, s)) = wedge(x, b) {
            put(&mut z, [p, q], h * s);
        }
    }
    if let Some((x, h)) = ss(b, e, f) {
        if let Some((p, q, s)) = wedge(a, x) {
            put(&mut z, [p, q], h * s);
        }
    }
    z
}
fn wrow(k: [usize; 3], i: usize, up: bool) -> Map<[usize; 3], Q> {
    let (e, f) = root(i, up);
    let mut z = Map::new();
    for m in 0..3 {
        if let Some((x, h)) = rs(k[m], e, f) {
            if k.contains(&x) {
                continue;
            }
            let mut w = k;
            w[m] = x;
            let s = sign(
                (0..3)
                    .flat_map(|j| (j + 1..3).map(move |l| (j, l)))
                    .filter(|&(j, l)| w[j] > w[l])
                    .count() as u32,
            );
            w.sort_unstable();
            put(&mut z, w, h * s);
        }
    }
    z
}
fn bridge(ch: u32) -> Value {
    let top = if ch == 0 { [0, 24] } else { [8, 16] };
    assert!((0..5).all(|i| crow(top, i, true).is_empty()));
    let mut bags = Map::<C2, (Map<C2, Q>, Map<[usize; 3], Q>)>::new();
    let mut todo =
        std::collections::VecDeque::from([(Map::from([(top, I)]), Map::from([([0, 1, 2], I)]))]);
    let apply_c = |u: &Map<C2, Q>, r, b| {
        let mut z = Map::new();
        for (&k, &x) in u {
            add(&mut z, &crow(k, r, b), x);
        }
        z
    };
    let apply_w = |u: &Map<[usize; 3], Q>, r, b| {
        let mut z = Map::new();
        for (&k, &x) in u {
            add(&mut z, &wrow(k, r, b), x);
        }
        z
    };
    while let Some((mut a, mut b)) = todo.pop_front() {
        while let Some((&k, &v)) = a.first_key_value() {
            if let Some((c, d)) = bags.get(&k) {
                add(&mut a, c, -v);
                add(&mut b, d, -v);
            } else {
                let s = I / v;
                a.values_mut().for_each(|x| *x = *x * s);
                b.values_mut().for_each(|x| *x = *x * s);
                for i in 0..5 {
                    todo.push_back((apply_c(&a, i, false), apply_w(&b, i, false)));
                }
                bags.insert(k, (a.clone(), b.clone()));
                break;
            }
        }
        if a.len() == 0 {
            assert!(b.is_empty());
        }
    }
    assert_eq!(bags.len(), 120);
    let mut explicit = Map::new();
    for &k in bags.keys() {
        let mut a = Map::from([(k, I)]);
        let mut b = Map::new();
        while let Some((&j, &v)) = a.first_key_value() {
            let (c, d) = &bags[&j];
            add(&mut a, c, -v);
            add(&mut b, d, v);
        }
        assert!(!b.is_empty());
        explicit.insert(k, b);
    }
    let mut codim = Map::<[usize; 3], Map<[usize; 3], Q>>::new();
    for mut z in explicit.values().cloned() {
        loop {
            let (&k, &v) = z.first_key_value().expect("codomain dependence");
            if let Some(a) = codim.get(&k) {
                add(&mut z, a, -v);
            } else {
                let s = I / v;
                z.values_mut().for_each(|x| *x = *x * s);
                codim.insert(k, z);
                break;
            }
        }
    }
    assert_eq!(codim.len(), 120);
    let mut checks = 0;
    for (&k, a) in &explicit {
        for i in 0..5 {
            for up in [false, true] {
                let mut b = Map::new();
                for (j, x) in crow(k, i, up) {
                    add(&mut b, &explicit[&j], x);
                }
                assert_eq!(b, apply_w(a, i, up));
                checks += 1;
            }
        }
    }
    json!({"charge_chirality":ch,"abstract_highest_charge_pair":top,"abstract_highest_vector_triple":[0,1,2],"columns":explicit.len(),"equivariance_checks":checks,"images":explicit.iter().map(|(k,v)|json!([k,ser(v)])).collect::<Vec<_>>()})
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct QC(Q, Q);
impl QC {
    fn m(self) -> i128 {
        fn fm(x: Q) -> i128 {
            let (mut e, mut b, mut y) = (P - 2, x.1 % P, 1);
            while e > 0 {
                if e & 1 != 0 {
                    y = y * b % P;
                }
                e >>= 1;
                b = b * b % P;
            }
            (x.0 * y).rem_euclid(P)
        }
        (fm(self.0) + 41224 * fm(self.1)).rem_euclid(P)
    }
    fn conj(self) -> Self {
        Self(self.0, -self.1)
    }
    fn ser(self) -> [[String; 2]; 2] {
        [self.0.ser(), self.1.ser()]
    }
}
impl Add for QC {
    type Output = Self;
    fn add(self, x: Self) -> Self {
        Self(self.0 + x.0, self.1 + x.1)
    }
}
impl Mul for QC {
    type Output = Self;
    fn mul(self, x: Self) -> Self {
        Self(self.0 * x.0 - self.1 * x.1, self.0 * x.1 + self.1 * x.0)
    }
}
fn pc<T: Ord>(z: &mut Map<T, QC>, k: T, v: QC) {
    let x = z.get(&k).copied().unwrap_or(QC(O, O)) + v;
    if x == QC(O, O) {
        z.remove(&k);
    } else {
        z.insert(k, x);
    }
}
fn corner(i: usize) -> [(usize, QC); 2] {
    let x = i % 5;
    let y = i / 5 == 1;
    if x == 4 {
        if y {
            [(0, QC(Q::n(1, 2), O)), (9, QC(O, Q::n(1, 4)))]
        } else {
            [(0, QC(I, O)), (9, QC(O, Q::n(-1, 2)))]
        }
    } else if y {
        [
            (2 * x + 1, QC(Q::n(1, 2), O)),
            (2 * x + 2, QC(Q::n(-1, 2), O)),
        ]
    } else {
        [(2 * x + 1, QC(I, O)), (2 * x + 2, QC(I, O))]
    }
}
fn native_pairs(path: &str, bridges: &[Value; 2]) -> Value {
    let p = fs::read(path).unwrap();
    let sha = h(&p);
    assert_eq!(
        sha,
        "3d7e83cc25f394b3e33adcfdac886d24ebb6a8009b83c11d2661d4fadb10e24a"
    );
    let mut d = Map::<usize, Map<u32, QC>>::new();
    for l in std::str::from_utf8(&p).unwrap().lines().skip(1) {
        let x: Vec<i128> = l
            .split_ascii_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        assert_eq!(x.len(), 6);
        let w = (x[0] as usize, x[1] as u32);
        assert_eq!(w.0.count_ones(), 3);
        assert_eq!(w.1.count_ones(), 2);
        let q = QC(Q::n(x[2], x[4]), Q::n(x[3], x[4]));
        assert_eq!(q.m(), x[5]);
        assert!(d.entry(w.0).or_default().insert(w.1, q).is_none());
    }
    assert_eq!(d.len(), 120);
    let mut results = vec![];
    for (ch, b) in bridges.iter().enumerate() {
        let mut zz = vec![];
        let mut piv = Map::<u32, Map<u32, i128>>::new();
        for v in b["images"].as_array().unwrap() {
            let k = v[0].clone();
            let mut out = Map::new();
            for z in v[1].as_array().unwrap() {
                let x: Src = serde_json::from_value(z[0].clone()).unwrap();
                let qq: [String; 2] = serde_json::from_value(z[1].clone()).unwrap();
                let q = QC(Q::n(qq[0].parse().unwrap(), qq[1].parse().unwrap()), O);
                for (i, a) in corner(x[0]) {
                    for (j, b) in corner(x[1]) {
                        for (k, c) in corner(x[2]) {
                            if i == j || i == k || j == k {
                                continue;
                            }
                            let sg = sign(u32::from(i > j) + u32::from(i > k) + u32::from(j > k));
                            let m = (1 << i) | (1 << j) | (1 << k);
                            for (&n, &r) in &d[&m] {
                                pc(
                                    &mut out,
                                    n,
                                    QC(sg, O) * q * a * b * c * if ch == 0 { r } else { r.conj() },
                                );
                            }
                        }
                    }
                }
            }
            if k == b["abstract_highest_charge_pair"] {
                assert_eq!(out, Map::from([(3, QC(I, O))]));
            }
            let mut x: Map<_, _> = out
                .iter()
                .filter_map(|(&k, v)| {
                    let a = v.m();
                    (a != 0).then_some((k, a))
                })
                .collect();
            loop {
                let (&i, &z) = x.first_key_value().expect("native pair dependence");
                if let Some(y) = piv.get(&i) {
                    for (&k, &r) in y {
                        let o = (x.get(&k).copied().unwrap_or(0) - z * r).rem_euclid(P);
                        if o == 0 {
                            x.remove(&k);
                        } else {
                            x.insert(k, o);
                        }
                    }
                } else {
                    let (mut b, mut g, mut e) = (z, 1, P - 2);
                    while e > 0 {
                        if e & 1 != 0 {
                            g = g * b % P;
                        }
                        b = b * b % P;
                        e >>= 1;
                    }
                    x.values_mut().for_each(|v| *v = *v * g % P);
                    piv.insert(i, x);
                    break;
                }
            }
            zz.push(json!([
                k,
                out.iter()
                    .map(|(k, v)| json!([k, v.ser(), v.m()]))
                    .collect::<Vec<_>>()
            ]));
        }
        assert_eq!(piv.len(), 120);
        results.push(json!({"charge_chirality":ch,"native_pair_basis_rank":piv.len(),"native_graph_root":if ch==0{"c"}else{"-c"},"images":zz}));
    }
    json!({"archived_pair_sha":sha,"field":"Q(c), c^2=-1, c -> 41224; row [abstract pair, native pair rows]","charts":results})
}
