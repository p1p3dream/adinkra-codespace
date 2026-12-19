use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap as M, VecDeque},
    ops::{Add, Div, Mul, Neg},
};
const H: [i128; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
const P: i128 = 65521;
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
struct Q(i128, i128);
const Z: Q = Q(0, 1);
const U: Q = Q(1, 1);
fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a
}
impl Q {
    fn n(a: i128, b: i128) -> Self {
        assert_ne!(b, 0);
        let d = gcd(a, b) * b.signum();
        Q(a / d, b / d)
    }
    fn ser(self) -> [String; 2] {
        [self.0.to_string(), self.1.to_string()]
    }
}
impl Add for Q {
    type Output = Self;
    fn add(self, x: Self) -> Self {
        let g = gcd(self.1, x.1);
        let p = self.1 / g;
        let q = x.1 / g;
        let n = self.0 * q + x.0 * p;
        let h = gcd(n, g);
        Q(n / h, p * (x.1 / h))
    }
}
impl Neg for Q {
    type Output = Self;
    fn neg(self) -> Self {
        Q(-self.0, self.1)
    }
}
impl Mul for Q {
    type Output = Self;
    fn mul(self, x: Self) -> Self {
        let a = gcd(self.0, x.1);
        let b = gcd(x.0, self.1);
        Q::n(self.0 / a * (x.0 / b), self.1 / b * (x.1 / a))
    }
}
impl Div for Q {
    type Output = Self;
    fn div(self, x: Self) -> Self {
        self * Q::n(x.1, x.0)
    }
}
type V = M<u8, Q>;
type E = M<usize, Q>;
type Lab = [i32; 4];
fn ins<K: Ord>(a: &mut M<K, Q>, k: K, x: Q) {
    let z = a.get(&k).copied().unwrap_or(Z) + x;
    if z == Z {
        a.remove(&k);
    } else {
        a.insert(k, z);
    }
}
fn add<K: Ord + Copy>(a: &mut M<K, Q>, b: &M<K, Q>, c: Q) {
    for (&k, &x) in b {
        ins(a, k, c * x);
    }
}
fn sg(n: u32) -> i128 {
    if n % 2 == 0 { 1 } else { -1 }
}
fn g(i: usize, u: u8) -> Option<(u8, i128)> {
    let j = i.min(15 - i);
    let b = 1u8 << j;
    if (u & b != 0) != (i < 8) {
        return None;
    }
    Some((
        u ^ b,
        sg((u & (b - 1)).count_ones()) * if i < 8 { 2 * H[i] } else { 1 },
    ))
}
fn sw(i: usize) -> Lab {
    std::array::from_fn(|r| 1 - 2 * ((i >> (3 - r)) & 1) as i32)
}
fn raise(i: usize, r: usize) -> Option<usize> {
    let mut a = sw(i);
    a[r] += 2;
    if r < 3 {
        a[r + 1] -= 2;
    }
    (0..16).find(|&i| sw(i) == a)
}
fn roots(r: usize, up: bool) -> Vec<(usize, usize, i128)> {
    (0..16)
        .filter_map(|i| raise(i, r).map(|j| if up { (i, j, 1) } else { (j, i, 1) }))
        .collect()
}
// Literal 4 times the left compact spin lift. C is a label map on the 16 charges.
fn lift(c: &[(usize, usize, i128)], u: u8) -> V {
    let mut v = V::new();
    for &(i, j, k) in c {
        if let Some((v0, b)) = g(15 - i, u) {
            if let Some((v1, e)) = g(j, v0) {
                ins(&mut v, v1, Q(k * H[i] * b * e, 1));
            }
        }
    }
    v
}
fn act(a: &V, c: &[V]) -> V {
    let mut v = V::new();
    for (&t, &q) in a {
        add(&mut v, &c[t as usize], q);
    }
    v
}
fn et(t: u8) -> V {
    V::from([(t, U)])
}
fn verify(q: &[V], t: u8) {
    assert!(q[t as usize].is_empty());
}
fn read(path: &str, pin: &str) -> Value {
    let b = std::fs::read(path).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), pin);
    serde_json::from_slice(&b).unwrap()
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 3);
    let tpin = "7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1";
    let hpin = "15d837f23b14ac2e88f85171877636741728d1af0ff04a7afbc992b2378d6a7c";
    let t = read(&a[1], tpin);
    let h = read(&a[2], hpin);
    assert_eq!(h["dual_highest_fock_rows"]["44"], json!([[255, 1]]));
    assert_eq!(h["dual_highest_fock_rows"]["84"], json!([[63, 1]]));
    let mut weights = vec![];
    for u in 0..=255u8 {
        let w: [i128; 4] = std::array::from_fn(|r| {
            let c = (0..16)
                .map(|i| (i, i, i128::from(sw(i)[r])))
                .collect::<Vec<_>>();
            let v = lift(&c, u);
            assert!(v.keys().all(|&v| v == u));
            let a = v.get(&u).copied().unwrap_or(Z);
            assert_eq!(a.1, 1);
            assert_eq!(a.0 % 4, 0);
            let w = a.0 / 4;
            assert_eq!(
                (2 * t["gate"][0][r][u as usize].as_i64().unwrap() as i128).rem_euclid(P),
                w.rem_euclid(P)
            );
            w
        });
        weights.push(w);
    }
    assert_eq!((weights[0], weights[192]), ([4, 0, 0, 0], [2, 2, 2, 0]));
    assert_eq!(weights.iter().filter(|&&w| w == weights[0]).count(), 1);
    assert_eq!(weights.iter().filter(|&&w| w == weights[192]).count(), 1);
    let pos: Vec<Vec<V>> = (0..4)
        .map(|r| (0..=255).map(|u| lift(&roots(r, true), u)).collect())
        .collect();
    let neg: Vec<Vec<V>> = (0..4)
        .map(|r| (0..=255).map(|u| lift(&roots(r, false), u)).collect())
        .collect();
    for q in &pos {
        verify(q, 0);
        verify(q, 192);
    }
    let mut comm_checks = 0;
    for up in [false, true] {
        for r in 0..4 {
            let lm = roots(r, up);
            let m = if up { &pos[r] } else { &neg[r] };
            for x in 0..=255u8 {
                for i in 0..16 {
                    let mut comm = V::new();
                    if let Some((u, c)) = g(i, x) {
                        add(&mut comm, &m[u as usize], Q(c, 1));
                    }
                    for (&u, &c) in &m[x as usize] {
                        if let Some((v, d)) = g(i, u) {
                            ins(&mut comm, v, -c * Q(d, 1));
                        }
                    }
                    let mut expected = V::new();
                    for &(s, t, k) in &lm {
                        if s == i {
                            if let Some((v, d)) = g(t, x) {
                                ins(&mut expected, v, Q(4 * k * d, 1));
                            }
                        }
                    }
                    assert_eq!(comm, expected);
                    comm_checks += 1;
                }
            }
        }
    }
    // Whole 256-state matrix-unit control, in the same sign as the root quadratics.
    for u in 0..=255u8 {
        let x = g(6, u)
            .and_then(|(a, b)| g(7, a).map(|(c, d)| (c, b * d)))
            .filter(|&(a, _)| a == 0);
        assert_eq!(x, if u == 192 { Some((0, -4)) } else { None });
    }
    let mut echelon = M::<u8, (V, E)>::new();
    let mut words = Vec::<(usize, Vec<usize>, V)>::new();
    for (dim, w) in [(44, 0), (84, 192)] {
        let before = words.len();
        let mut todo = VecDeque::from([(Vec::new(), et(w))]);
        while let Some((pbw, v)) = todo.pop_front() {
            let mut a = v.clone();
            let ix = words.len();
            let mut x = E::from([(ix, U)]);
            while let Some((&k, &c)) = a.first_key_value() {
                if let Some((b, y)) = echelon.get(&k) {
                    add(&mut a, b, -c);
                    add(&mut x, y, -c);
                } else {
                    for x in a.values_mut() {
                        *x = *x / c;
                    }
                    for x in x.values_mut() {
                        *x = *x / c;
                    }
                    echelon.insert(k, (a, x));
                    words.push((dim, pbw.clone(), v.clone()));
                    for r in 0..4 {
                        let mut p = pbw.clone();
                        p.push(r);
                        let a = act(&v, &neg[r]);
                        if !a.is_empty() {
                            todo.push_back((p, a));
                        }
                    }
                    break;
                }
            }
        }
        assert_eq!(words.len() - before, dim);
    }
    let mut dual = vec![V::new(); 128];
    for u in (0..=255u8).filter(|m| m.count_ones() % 2 == 0) {
        let mut q = et(u);
        let mut x = E::new();
        while let Some((&u, &c)) = q.first_key_value() {
            let (p, d) = &echelon[&u];
            add(&mut q, p, -c);
            add(&mut x, d, c);
        }
        for (j, a) in x {
            ins(&mut dual[j], u, a);
        }
    }
    for (j, (_, _, v)) in words.iter().enumerate() {
        for (i, row) in dual.iter().enumerate() {
            let x = v
                .iter()
                .map(|(k, &x)| x * row.get(k).copied().unwrap_or(Z))
                .fold(Z, |a, b| a + b);
            assert_eq!(x, if i == j { U } else { Z });
        }
    }
    // On the actual even S oscillator the trace of the universal coevaluation
    // on T must be P_T/dim: it is invariant, whereas the rank-one highest is not.
    let mut compact_projector_checks = 0;
    for d in [44, 84] {
        let proj = (0..=255u8)
            .map(|t| {
                let mut p = V::new();
                for ((n, _, x), xi) in words.iter().zip(&dual) {
                    if *n == d {
                        add(&mut p, x, xi.get(&t).copied().unwrap_or(Z));
                    }
                }
                p
            })
            .collect::<Vec<_>>();
        let mut tr = Z;
        for t in 0..=255u8 {
            tr = tr + proj[t as usize].get(&t).copied().unwrap_or(Z);
            assert_eq!(act(&proj[t as usize], &proj), proj[t as usize]);
            for a in pos.iter().chain(&neg) {
                assert_eq!(act(&proj[t as usize], a), act(&a[t as usize], &proj));
                compact_projector_checks += 1;
            }
        }
        assert_eq!(tr, Q(d as i128, 1));
    }
    let paired = words
        .iter()
        .zip(&dual)
        .map(|((dim, w, v), xi)| {
            json!({
                "dimension":dim,"chronological_lowering":w,
                "left_vector":v.iter().map(|(k,x)|json!([k,x.ser()])).collect::<Vec<_>>(),
                "left_dual":xi.iter().map(|(k,x)|json!([k,x.ser()])).collect::<Vec<_>>()
            })
        })
        .collect::<Vec<_>>();
    let stats = [44, 84].map(|d| {
        let l = words
            .iter()
            .zip(&dual)
            .filter(|((n, _, _), _)| *n == d)
            .collect::<Vec<_>>();
        json!({"dimension":d,"max_word":l.iter().map(|((_,w,_),_)|w.len()).max().unwrap(),
            "left_vector_terms":l.iter().map(|((_,_,v),_)|v.len()).sum::<usize>(),
            "left_dual_terms":l.iter().map(|(_,v)|v.len()).sum::<usize>()})
    });
    println!(
        "{}",
        json!({"schema":"p05-marked-source-left-active-compact-trace-v1","table_sha":tpin,"archived_right_dual_highest_sha":hpin,"left_highest":[[44,0],[84,192]],"matrix_unit_84":"-P0 S7 S6/4 (S6 acts first)","root_convention":"r0..r3 archived B4 simple roots, times 4; apply chronological roots equally on full cochain","trace":"(1/dim) sum_i (xi_i tensor Id) rho_raw(word_i) on one marked cochain before point evaluation","stats":stats,"rows":paired,"checks":{"exact_dual_pairs":16384,"all_left_cartans":1024,"exact_matrix_unit_columns":256,"left_root_charge_commutators":comm_checks,"compact_projector_commutators":compact_projector_checks},"physical_reads":0})
    );
}
