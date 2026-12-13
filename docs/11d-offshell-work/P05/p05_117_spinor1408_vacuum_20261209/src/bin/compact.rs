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
    let blob = bytes(
        &args[1],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    let anc: Value = serde_json::from_slice(&bytes(
        &args[2],
        "0ffc5f7ba8b82661f2369b30a6bff482fca29ab2d5240c9abc73492862381c90",
    ))
    .unwrap();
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
    let wt = [3, 1, 1, 1];
    let cand = (0..256)
        .filter(|v| {
            wt.iter()
                .enumerate()
                .all(|(k, &n)| acts[&(2 * k + 1, 2 * k + 2)][*v] == V::from([(*v, r(n, 2))]))
        })
        .collect::<Vec<_>>();
    assert_eq!(cand.len(), 1);
    let top = V::from([(cand[0], r(1, 1))]);
    for row in anc["raising_pairs"].as_array().unwrap() {
        let mut z = V::new();
        for l in row.as_array().unwrap() {
            let a = l[0].as_u64().unwrap() as usize;
            let b = l[1].as_u64().unwrap() as usize;
            let s = l[2]
                .as_str()
                .unwrap()
                .split('/')
                .map(|t| t.parse::<i128>().unwrap())
                .collect::<Vec<_>>();
            comb(
                &mut z,
                r(s[0], *s.get(1).unwrap_or(&1)),
                &apply(&acts[&(a, b)], &top),
            );
        }
        assert!(z.is_empty());
    }
    let mut queue = VecDeque::from([top]);
    let mut pivot: Map<usize, V> = Map::new();
    while let Some(mut z) = queue.pop_front() {
        while let Some((&i, &v)) = z.first_key_value() {
            if let Some(w) = pivot.get(&i) {
                comb(&mut z, v.neg(), w)
            } else {
                scale(&mut z, v.inv());
                for a in acts.values() {
                    queue.push_back(apply(a, &z));
                }
                pivot.insert(i, z);
                break;
            }
        }
    }
    assert_eq!(pivot.len(), 128);
    assert_eq!(cand[0].count_ones() % 2, 1);
    println!(
        "{}",
        json!({"exact_compact_highest_mask":cand[0],"doubled_B4_weight":wt,"compact_generators":36,"raising_operators":4,"exact_orbit_dimension":pivot.len()})
    );
}
