use num_bigint::BigInt;
use num_rational::BigRational as Q;
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap as Map, env, fs, process::Command};
type M = [[i64; 32]; 32];
type R = Map<(u8, u16), Q>;
fn q(n: i64) -> Q {
    Q::from_integer(n.into())
}
fn s(n: u32) -> i64 {
    1 - 2 * (n % 2) as i64
}
fn h(i: usize) -> i64 {
    s((i & 5).count_ones())
}
fn mat(f: impl Fn(usize, usize) -> i64) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| f(i, j)))
}
fn mul(a: &M, b: &M) -> M {
    mat(|i, j| (0..32).map(|k| a[i][k] * b[k][j]).sum())
}
fn pin(f: &str, h: &str) -> Vec<u8> {
    let b = fs::read(f).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    b
}
fn put<K: Ord + Copy>(r: &mut Map<K, Q>, k: K, x: Q) {
    if x == q(0) {
        return;
    }
    let y = r.entry(k).or_insert_with(|| q(0));
    *y += x;
    if *y == q(0) {
        r.remove(&k);
    }
}
fn g(i: usize, u: u8) -> Option<(u8, i64)> {
    let j = i.min(15 - i);
    let bit = 1 << j;
    if (u & bit != 0) != (i < 8) {
        return None;
    }
    Some((
        u ^ bit,
        s((u & (bit - 1)).count_ones()) * if i < 8 { -2 * h(j) } else { 1 },
    ))
}
fn spin(n: &M, u: u8) -> Map<u8, Q> {
    let mut out = Map::new();
    for i in 0..16 {
        for j in 0..16 {
            let c = n[j][i];
            if c == 0 {
                continue;
            }
            if let Some((v, d)) = g(15 - i, u) {
                if let Some((w, e)) = g(j, v) {
                    put(&mut out, w, q(-c * h(i) * d * e) / q(4));
                }
            }
        }
    }
    out
}
fn sg_between(m: u16, i: usize, j: usize) -> i64 {
    let lo = i.min(j);
    let hi = i.max(j);
    s((m & (((1u16 << hi) - 1) ^ ((1u16 << (lo + 1)) - 1))).count_ones())
}
fn root(n: &M, r: &R) -> R {
    let mut out = R::new();
    for (&(u, m), x) in r {
        for (v, c) in spin(n, u) {
            put(&mut out, (v, m), c * x);
        }
        // Reader gives transpose of exterior action on output words.
        for i in 0..16 {
            if m >> i & 1 == 0 {
                continue;
            }
            for j in 0..16 {
                let c = n[i][j];
                if c == 0 {
                    continue;
                }
                if i == j {
                    put(&mut out, (u, m), q(c) * x)
                } else if m >> j & 1 == 0 {
                    put(
                        &mut out,
                        (u, m ^ (1 << i) ^ (1 << j)),
                        q(c * sg_between(m, i, j)) * x,
                    )
                }
            }
        }
    }
    out
}
fn transport(n: &M, t: i64, r: &R) -> (R, usize) {
    let mut out = r.clone();
    let mut v = r.clone();
    for i in 1..=18 {
        v = root(n, &v);
        if v.is_empty() {
            return (out, i);
        }
        for (&k, c) in &mut v {
            *c *= q(t) / q(i as i64);
            put(&mut out, k, c.clone());
        }
    }
    panic!("nilpotence bound");
}
// Genuine vacuum adapter: native active raw theta order (local labels 0..15).
type F = Map<u16, i64>;
fn add(v: &mut F, k: u16, c: i64) {
    let z = v.get(&k).unwrap_or(&0) + c;
    if z == 0 {
        v.remove(&k);
    } else {
        v.insert(k, z);
    }
}
fn op(v: &F, i: usize, left: bool) -> F {
    let j = 15 - i;
    let mut z = F::new();
    for (&m, &a) in v {
        let x = 1 << i;
        let y = 1 << j;
        if m & x != 0 {
            add(&mut z, m ^ x, a * s((m & (x - 1)).count_ones()));
        }
        if m & y == 0 {
            add(
                &mut z,
                m ^ y,
                a * h(i) * if left { 1 } else { -1 } * s((m & (y - 1)).count_ones()),
            );
        }
    }
    z
}
fn constant(b: u8, u: u8) -> i64 {
    let mut o = F::from([(0, 1)]);
    for i in 0..8 {
        for (m, c) in o.clone() {
            add(&mut o, m | (1 << i) | (1 << (15 - i)), h(i) * c);
        }
    }
    for i in (0..8).rev() {
        if u >> i & 1 != 0 {
            o = op(&o, 15 - i, false);
        }
    }
    for i in (0..8).rev() {
        if b >> i & 1 != 0 {
            o = op(&o, i, true);
        }
    }
    let c = o.get(&0).copied().unwrap_or(0);
    assert_eq!(c != 0, b == u);
    c
}
fn dual(m: u16) -> (usize, i64) {
    let mut v = 65535u16;
    let mut k = 1;
    for i in (0..16).rev() {
        if m >> i & 1 != 0 {
            k *= s((v & ((1 << i) - 1)).count_ones());
            v ^= 1 << i;
        }
    }
    assert_eq!(v.count_ones(), 1);
    (v.trailing_zeros() as usize, k)
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3);
    let raw = pin(
        &a[1],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    pin(
        &a[2],
        "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796",
    );
    let gs: Vec<_> = (0..11)
        .map(|j| {
            mat(|i, k| {
                let p = 72 + 2 * (1024 * j + 32 * i + k);
                i16::from_le_bytes([raw[p], raw[p + 1]]) as i64
            })
        })
        .collect();
    let l = mul(&gs[7], &gs[8]);
    let m = mul(&gs[3], &gs[7]);
    assert_eq!(mul(&l, &m), [[0; 32]; 32]);
    assert_eq!(mul(&m, &l), [[0; 32]; 32]);
    let cp = mat(|i, j| gs[3][i][j] - 2 * gs[8][i][j]);
    for j in 0..16 {
        let rad = l[j][0] * 2 + l[j][7] * 2 + m[j][0] + m[j][7];
        assert_eq!(rad, cp[j][8] + cp[j][15]);
        assert_eq!(
            rad,
            if j == 11 {
                -1
            } else if j == 12 {
                2
            } else {
                0
            }
        );
    }
    let raw = Command::new("gzip").args(["-cd", &a[2]]).output().unwrap();
    assert!(raw.status.success());
    let (_, entries) = std::str::from_utf8(&raw.stdout)
        .unwrap()
        .split_once("\"entries\":[[")
        .unwrap();
    let mut source = R::new();
    let mut coverage = Map::new();
    for part in entries.strip_suffix("]]}").unwrap().split("],[") {
        let (hd, post) = part.split_once(",[").unwrap();
        let mut head = hd.split(',').map(|x| x.parse::<i64>().unwrap());
        let o = head.next().unwrap();
        let r = head.next().unwrap();
        let u: u8 = head.next().unwrap().try_into().unwrap();
        let (word, coeff) = post.split_once("],").unwrap();
        let mut m = 0u16;
        for i in word.split(',').filter(|x| !x.is_empty()) {
            m |= 1 << i.parse::<u8>().unwrap();
        }
        let n = m.count_ones();
        if n < 15 {
            continue;
        }
        *coverage.entry((r, n, o)).or_insert(0usize) += 1;
        assert_eq!((r, n, o), (4, 15, 0));
        let (a, b) = coeff.split_once(',').unwrap();
        let x = Q::new(a.parse::<BigInt>().unwrap(), b.parse::<BigInt>().unwrap());
        assert!(source.insert((u, m), x).is_none());
    }
    assert!(!source.is_empty());
    let mut result = Vec::new();
    let mut b_common = None;
    let mut arms = Vec::new();
    for eps in [1, -1] {
        let (x, n) = transport(&l, 2 * eps, &source);
        let (y, k) = transport(&m, eps, &x);
        let (x0, _) = transport(&m, eps, &source);
        assert_eq!(transport(&l, 2 * eps, &x0).0, y);
        arms.push((eps, n, k, y));
    }
    for b in 0..=255u8 {
        if arms
            .iter()
            .all(|(_, _, _, y)| y.keys().any(|&(u, _)| u == b))
        {
            b_common = Some(b);
            break;
        }
    }
    let b = b_common.unwrap();
    let raw_factor = constant(b, b);
    assert_ne!(raw_factor, 0);
    for (eps, n, k, y) in arms {
        let mut theta = Map::<usize, Q>::new();
        let mut native = Vec::new();
        for (&(u, m), coef) in &y {
            if u != b {
                continue;
            }
            let (j, sg) = dual(m);
            let pre = coef * q(raw_factor * sg) / q(16); // 1/s^4, s=2; active-first sign even here.
            native.push(serde_json::json!({"packed_mask":m,"preimage_theta":j,"unscaled_morita":coef.to_string(),"native_raw":pre.to_string()}));
            // U_eps^-1=(I+eps A' upper−eps δ A' lower)/s. Only radical preimage rows contribute.
            put(&mut theta, j, &pre / q(2));
            for t in 0..16 {
                let c = eps * cp[j][t];
                put(&mut theta, t + 16, &pre * q(c) / q(2));
            }
        }
        assert!(!theta.is_empty());
        result.push(serde_json::json!({"leg":eps,"nilpotence_orders":[n,k],"native":native,
  "raw_after":theta.into_iter().map(|(j,c)|serde_json::json!([j,c.to_string()])).collect::<Vec<_>>() }));
    }
    println!("{}",serde_json::to_string_pretty(&serde_json::json!({"s":2,"delta":"-3/2","seed_coverage":coverage.into_iter().map(|((r,m,o),n)|[r,m as i64,o,n as i64]).collect::<Vec<_>>(),"left_b":b,"active_constant":raw_factor,"curve_legs":result})).unwrap());
}
