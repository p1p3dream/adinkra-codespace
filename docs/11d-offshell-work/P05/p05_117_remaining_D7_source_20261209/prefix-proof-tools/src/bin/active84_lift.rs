use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap as Map, VecDeque},
    fs,
};
const P: i128 = 65521;
type V = Map<usize, R>;
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct R(i128, i128);
fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}
fn r(a: i128, b: i128) -> R {
    assert_ne!(b, 0);
    let g = gcd(a, b) * b.signum();
    R(a / g, b / g)
}
impl R {
    fn mul(self, b: R) -> R {
        r(self.0 * b.0, self.1 * b.1)
    }
    fn add(self, b: R) -> R {
        r(self.0 * b.1 + b.0 * self.1, self.1 * b.1)
    }
    fn neg(self) -> R {
        R(-self.0, self.1)
    }
    fn inv(self) -> R {
        r(self.1, self.0)
    }
    fn md(self) -> i128 {
        assert_ne!(self.1 % P, 0);
        let mut n = P - 2;
        let (mut x, mut y) = (self.1 % P, 1);
        while n > 0 {
            if n & 1 == 1 {
                y = y * x % P
            }
            x = x * x % P;
            n >>= 1
        }
        (self.0 * y).rem_euclid(P)
    }
}
fn put(a: &mut V, k: usize, x: R) {
    let v = x.add(a.get(&k).copied().unwrap_or(R(0, 1)));
    if v.0 != 0 {
        a.insert(k, v);
    } else {
        a.remove(&k);
    }
}
fn comb(a: &mut V, s: R, b: &V) {
    for (&k, &v) in b {
        put(a, k, s.mul(v));
    }
}
fn scale(a: &mut V, s: R) {
    for v in a.values_mut() {
        *v = v.mul(s)
    }
}
fn sign(n: u32) -> i128 {
    if n % 2 == 0 { 1 } else { -1 }
}
fn g(i: usize, u: usize) -> Option<(usize, i128)> {
    let j = i.min(15 - i);
    let b = 1 << j;
    if (u & b != 0) != (i < 8) {
        return None;
    }
    Some((
        u ^ b,
        sign((u & (b - 1)).count_ones())
            * if i < 8 {
                2 * sign((j & 5).count_ones())
            } else {
                1
            },
    ))
}
fn bytes(path: &str, pin: &str) -> Vec<u8> {
    let b = fs::read(path).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), pin);
    b
}
fn geom(a: usize, b: usize, z: &V) -> V {
    let eta = [1, 1, -1, 1, -1, 1, -1, 1, -1];
    let mut o = V::new();
    for (&m, &x) in z {
        for (s, t, f) in [(a, b, eta[a]), (b, a, -eta[b])] {
            if m >> s & 1 == 1 && m >> t & 1 == 0 {
                let n = m ^ (1 << s);
                put(
                    &mut o,
                    n | (1 << t),
                    x.mul(R(
                        f * sign(
                            ((m & ((1 << s) - 1)).count_ones())
                                + ((n & ((1 << t) - 1)).count_ones()),
                        ),
                        1,
                    )),
                );
            }
        }
    }
    o
}
fn apply(a: &[V], z: &V) -> V {
    let mut o = V::new();
    for (&k, &c) in z {
        comb(&mut o, c, &a[k]);
    }
    o
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(
        args.len(),
        4,
        "active84_lift GAMMA_BIN OPERATOR_TABLES ACTIVE84_REFERENCE"
    );
    let ga = "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b";
    let ta = "3ab323218b0989e4973b5ce57ef92d57630b332a57758afcfcc5fa91ddb991e1";
    let an = "0ffc5f7ba8b82661f2369b30a6bff482fca29ab2d5240c9abc73492862381c90";
    let blob = bytes(&args[1], ga);
    assert_eq!(&blob[..8], b"SQPGATE1");
    let t: Value = serde_json::from_slice(&bytes(&args[2], ta)).unwrap();
    let anc: Value = serde_json::from_slice(&bytes(&args[3], an)).unwrap();
    assert_eq!(anc["active_left_mask"], 192);
    let mut gam = [[[0i128; 32]; 32]; 11];
    for i in 0..11264 {
        gam[i / 1024][i / 32 % 32][i % 32] =
            i16::from_le_bytes(blob[72 + 2 * i..74 + 2 * i].try_into().unwrap()) as i128;
    }
    let mut f = vec![gam[0]];
    for i in 2..6 {
        for s in [1, -1] {
            let mut x = gam[i];
            for v in 0..32 {
                for j in 0..32 {
                    x[v][j] += s * gam[i + 5][v][j];
                }
            }
            f.push(x);
        }
    }
    let mut acts = Map::new();
    for a in 0..9 {
        for b in a + 1..9 {
            let mut rows = vec![V::new(); 256];
            for j in 0..16 {
                for i in 0..16 {
                    let m = (0..32)
                        .map(|k| f[b][j + 16][k] * f[a][k][i + 16])
                        .sum::<i128>();
                    if m == 0 {
                        continue;
                    }
                    let h = sign((i.min(15 - i) & 5).count_ones());
                    for (u, row) in rows.iter_mut().enumerate() {
                        if let Some((v, x)) = g(15 - i, u) {
                            if let Some((w, y)) = g(j, v) {
                                put(row, w, r(h * m * x * y, 8));
                            }
                        }
                    }
                }
            }
            acts.insert((a, b), rows);
        }
    }
    let mut seed = V::new();
    for i in [1, 2] {
        for j in [3, 4] {
            for k in [5, 6] {
                seed.insert((1 << i) | (1 << j) | (1 << k), R(1, 1));
            }
        }
    }
    let top = V::from([(192, R(1, 1))]);
    let mut weight_candidates: Vec<_> = (0..256).collect();
    // Cartan H_l=J_(2l+1,2l+2). Check exact highest map independently on both inputs.
    for k in 0..4 {
        let a = 2 * k + 1;
        let b = a + 1;
        let target = if k < 3 { R(1, 1) } else { R(0, 1) };
        let rows = &acts[&(a, b)];
        for (i, row) in rows.iter().enumerate() {
            assert!(row.keys().all(|&j| i == j));
        }
        weight_candidates.retain(|&i| rows[i].get(&i).copied().unwrap_or(R(0, 1)) == target);
        let mut e = if k < 3 { top.clone() } else { V::new() };
        assert_eq!(apply(&acts[&(a, b)], &top), e);
        e = if k < 3 { seed.clone() } else { V::new() };
        assert_eq!(geom(a, b, &seed), e);
    }
    assert_eq!(weight_candidates, [192]);
    for row in anc["raising_pairs"].as_array().unwrap() {
        let (mut x, mut y) = (V::new(), V::new());
        for l in row.as_array().unwrap() {
            let (a, b) = (
                l[0].as_u64().unwrap() as usize,
                l[1].as_u64().unwrap() as usize,
            );
            let parts: Vec<_> = l[2]
                .as_str()
                .unwrap()
                .split('/')
                .map(|k| k.parse::<i128>().unwrap())
                .collect();
            let w = r(parts[0], *parts.get(1).unwrap_or(&1));
            comb(&mut x, w, &apply(&acts[&(a, b)], &top));
            comb(&mut y, w, &geom(a, b, &seed));
        }
        assert!(x.is_empty() && y.is_empty());
    }
    let mut q = VecDeque::from([(seed.clone(), top.clone())]);
    let mut piv = Map::<usize, (V, V)>::new();
    let mut ds = std::collections::BTreeSet::new();
    while let Some((mut a, mut b)) = q.pop_front() {
        let mut saved = false;
        while let Some((&k, &c)) = a.first_key_value() {
            if let Some((x, y)) = piv.get(&k) {
                comb(&mut a, c.neg(), x);
                comb(&mut b, c.neg(), y);
            } else {
                assert_ne!(c.md(), 0);
                ds.insert((c.0, c.1));
                scale(&mut a, c.inv());
                scale(&mut b, c.inv());
                assert!(a.values().chain(b.values()).all(|x| x.1 % P != 0));
                for (&(i, j), op) in &acts {
                    q.push_back((geom(i, j, &a), apply(op, &b)));
                }
                piv.insert(k, (a.clone(), b.clone()));
                saved = true;
                break;
            }
        }
        if !saved {
            assert!(
                b.is_empty(),
                "geometric relation failed on exact spin module"
            );
        }
    }
    assert_eq!(piv.len(), 84);
    let mut out = Map::new();
    for &k in piv.keys() {
        let mut a = V::from([(k, R(1, 1))]);
        let mut b = V::new();
        while let Some((&j, &v)) = a.first_key_value() {
            let (x, y) = &piv[&j];
            comb(&mut a, v.neg(), x);
            comb(&mut b, v, y);
        }
        out.insert(k, b);
    }
    assert_eq!(apply_to_map(&out, &seed), top);
    for (&k, v) in &out {
        for (&(i, j), op) in &acts {
            assert_eq!(
                apply_to_map(&out, &geom(i, j, &V::from([(k, R(1, 1))]))),
                apply(op, v)
            );
        }
    }
    let arc = t["spin"].as_object().unwrap();
    assert_eq!(arc.len(), 84);
    let mut exact = Map::new();
    let mut entries = 0;
    for (k, v) in out {
        let archived: Vec<[i128; 2]> = serde_json::from_value(arc[&k.to_string()].clone()).unwrap();
        let ar: Map<_, _> = archived.into_iter().map(|[k, c]| (k as usize, c)).collect();
        let actual: Map<_, _> = v
            .iter()
            .map(|(&k, &c)| (k, c.md()))
            .filter(|x| x.1 != 0)
            .collect();
        assert_eq!(actual, ar, "compact column {k}");
        entries += actual.len();
        exact.insert(
            k,
            v.into_iter()
                .map(|(i, c)| [i as i128, c.0, c.1])
                .collect::<Vec<_>>(),
        );
    }
    println!(
        "{}",
        json!({"gamma_sha":ga,"operator_tables_sha":ta,"highest_sha":an,"active_mask":192,"orbit_columns":84,"archive_nonzero_entries":entries,"exact_lie_intertwiner_checks":84*36,"exact_orbit_pivot_values":ds,"physical_reads":0,"exact_columns":exact})
    );
}
fn apply_to_map(a: &Map<usize, V>, z: &V) -> V {
    let mut o = V::new();
    for (k, c) in z {
        comb(&mut o, *c, &a[k]);
    }
    o
}
