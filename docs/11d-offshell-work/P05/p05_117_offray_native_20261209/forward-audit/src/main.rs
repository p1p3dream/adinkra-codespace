use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap as B, HashMap as H},
    env, fs,
    process::Command,
};
const P: i64 = 65521;
const TARGET: u32 = 0x00bf48e0;
type M = [[i64; 32]; 32];
type K = (u8, u8, u8, u16);
type R = H<K, i64>;
fn md(i: i64) -> i64 {
    i.rem_euclid(P)
}
fn pow(mut a: i64, mut n: i64) -> i64 {
    let mut b = 1;
    while n > 0 {
        if n & 1 > 0 {
            b = md(b * a)
        }
        a = md(a * a);
        n >>= 1;
    }
    b
}
fn inv(a: i64) -> i64 {
    assert_ne!(md(a), 0);
    pow(md(a), P - 2)
}
fn number(a: &str) -> i64 {
    if let Some(r) = a.strip_prefix('-') {
        return md(-number(r));
    }
    a.bytes().fold(0, |v, x| {
        assert!(x.is_ascii_digit());
        md(v * 10 + i64::from(x - b'0'))
    })
}
fn rat(a: &str, b: &str) -> i64 {
    md(number(a) * inv(number(b)))
}
fn sg(i: u32) -> i64 {
    1 - 2 * (i % 2) as i64
}
fn h(i: usize) -> i64 {
    sg((i & 5).count_ones())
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
fn nonzero<K: std::hash::Hash + Eq + Copy>(r: &mut H<K, i64>, k: K, d: i64) {
    let e = r.entry(k).or_default();
    *e = md(*e + d);
    if *e == 0 {
        r.remove(&k);
    }
}
fn opl(i: usize, u: u8) -> Option<(u8, i64)> {
    let j = i.min(15 - i);
    let bit = 1 << j;
    if (u & bit != 0) != (i < 8) {
        return None;
    }
    Some((
        u ^ bit,
        sg((u & (bit - 1)).count_ones()) * if i < 8 { -2 * h(i) } else { 1 },
    ))
}
fn right(n: &M, u: u8) -> Vec<(u8, i64)> {
    let mut out = H::new();
    for i in 0..16 {
        for j in 0..16 {
            let c = n[j][i];
            if c == 0 {
                continue;
            }
            if let Some((v, d)) = opl(15 - i, u) {
                if let Some((w, e)) = opl(j, v) {
                    nonzero(&mut out, w, -c * h(i) * d * e * inv(4));
                }
            }
        }
    }
    out.into_iter().collect()
}
fn radical(n: &[(usize, usize, i64)], m: u16) -> impl Iterator<Item = (u16, i64)> + '_ {
    n.iter().filter_map(move |&(a, b, z)| {
        if m >> b & 1 == 0 || m >> a & 1 != 0 {
            return None;
        }
        let lo = a.min(b);
        let hi = a.max(b);
        Some((
            m ^ (1 << a) ^ (1 << b),
            z * sg((m & (((1u16 << hi) - 1) ^ ((1u16 << (lo + 1)) - 1))).count_ones()),
        ))
    })
}
fn operate(n: &[(usize, usize, i64)], s: &[Vec<(u8, i64)>], v: &R, k: i64) -> R {
    let mut o = R::new();
    for (&(p, r, u, m), &c) in v {
        for &(v, d) in &s[u as usize] {
            nonzero(&mut o, (p, r, v, m), md(k * d) * c);
        }
        for (w, d) in radical(n, m) {
            nonzero(&mut o, (p, r, u, w), md(k * d) * c);
        }
    }
    o
}
fn exp(n: &M, t: i64, v: &R) -> (R, usize) {
    let ns: Vec<_> = (0..16)
        .flat_map(|i| (0..16).map(move |j| (i, j, n[i][j])))
        .filter(|x| x.2 != 0)
        .collect();
    assert!(ns.iter().all(|&(i, j, _)| i != j));
    let rs: Vec<_> = (0..=255u8).map(|u| right(n, u)).collect();
    let mut v = v.clone();
    let mut y = v.clone();
    for k in 1..=17 {
        v = operate(&ns, &rs, &v, md(t * inv(k)));
        if v.is_empty() {
            return (y, k as usize);
        }
        for (&a, &b) in &v {
            nonzero(&mut y, a, b);
        }
    }
    panic!("non-nilpotent")
}
fn add(v: &mut B<u16, i64>, k: u16, c: i64) {
    let z = v.get(&k).unwrap_or(&0) + c;
    if z == 0 {
        v.remove(&k);
    } else {
        v.insert(k, z);
    }
}
fn vacuum(u: u8) -> B<u16, i64> {
    let mut o = B::from([(0, 1)]);
    for i in 0..8 {
        for (m, c) in o.clone() {
            add(&mut o, m | (1 << i) | (1 << (15 - i)), h(i) * c);
        }
    }
    for t in (0..8).rev() {
        if u >> t & 1 == 0 {
            continue;
        }
        let i = 15 - t;
        let mut z = B::new();
        for (m, a) in o {
            let x = 1 << i;
            let y = 1 << t;
            if m & x != 0 {
                add(&mut z, m ^ x, a * sg((m & (x - 1)).count_ones()));
            }
            if m & y == 0 {
                add(&mut z, m ^ y, -a * h(i) * sg((m & (y - 1)).count_ones()));
            }
        }
        o = z;
    }
    o
}
fn theta_det(a: &M, raw: u32) -> i64 {
    let r: Vec<_> = (0..32).filter(|i| raw >> i & 1 != 0).collect();
    let c: Vec<_> = (0..32).filter(|i| TARGET >> i & 1 != 0).collect();
    assert_eq!(r.len(), 12);
    let mut d: [[i64; 12]; 12] = std::array::from_fn(|i| std::array::from_fn(|j| a[r[i]][c[j]]));
    let mut f = 1;
    for i in 0..12 {
        let Some(j) = (i..12).find(|&j| md(d[j][i]) != 0) else {
            return 0;
        };
        if i != j {
            d.swap(i, j);
            f = -f
        }
        let x = d[i][i];
        f = md(f * x);
        let xx = inv(x);
        for j in i + 1..12 {
            let s = md(d[j][i] * xx);
            for l in i + 1..12 {
                d[j][l] = md(d[j][l] - s * d[i][l]);
            }
        }
    }
    md(f)
}
fn theta_bank(cp: &M, eps: i64) -> B<(u8, u16), i64> {
    let a = mat(|i, j| {
        if i == j {
            2
        } else if i < 16 && j >= 16 {
            2 * eps * cp[i][j - 16]
        } else if i >= 16 && j < 16 {
            3 * eps * cp[i - 16][j]
        } else {
            0
        }
    });
    let partner: Vec<_> = (0..16)
        .map(|i| (0..16).find(|&j| cp[i][j] != 0).unwrap() + 16)
        .collect();
    let mask = |u: u32, i: usize| i64::from(u >> i & 1);
    let den = inv(pow(4, 12));
    let mut out = B::new();
    let ovs: Vec<_> = (0..=255u8).map(vacuum).collect();
    for r0 in 0..=65535u16 {
        let mut a0 = 0u16;
        let mut ok = true;
        for (i, &j) in partner.iter().enumerate() {
            let k = mask(TARGET, i) + mask(TARGET, j) - mask(u32::from(r0), i);
            if !(0..=1).contains(&k) {
                ok = false;
                break;
            }
            a0 |= (k as u16) << (j - 16);
        }
        if !ok {
            continue;
        }
        let det = theta_det(&a, u32::from(r0) | (u32::from(a0) << 16));
        if det == 0 {
            continue;
        }
        let packed = !r0;
        let mut w = 65535u16;
        let mut phase = 1;
        for i in (0..16).rev() {
            if packed >> i & 1 != 0 {
                let bit = 1 << i;
                phase *= sg((w & (bit - 1)).count_ones());
                w ^= bit;
            }
        }
        assert_eq!(w, r0);
        for u in 0..=255u8 {
            if let Some(&x) = ovs[u as usize].get(&a0) {
                let z = md(det * den * md(x * phase * sg(u.count_ones() * r0.count_ones())));
                if z != 0 {
                    assert!(out.insert((u, packed), z).is_none())
                }
            }
        }
    }
    out
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 6);
    let gg = pin(
        &a[1],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    pin(
        &a[2],
        "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796",
    );
    let gs: Vec<_> = (0..11)
        .map(|a| {
            mat(|i, j| {
                let k = 72 + 2 * (1024 * a + 32 * i + j);
                i16::from_le_bytes([gg[k], gg[k + 1]]) as i64
            })
        })
        .collect();
    let cp = mat(|i, j| gs[3][i][j] - 2 * gs[8][i][j]);
    let raw = Command::new("gzip").args(["-cd", &a[2]]).output().unwrap();
    assert!(raw.status.success());
    let (_, entries) = std::str::from_utf8(&raw.stdout)
        .unwrap()
        .split_once("\"entries\":[[")
        .unwrap();
    let mut source = R::new();
    for z in entries.strip_suffix("]]}").unwrap().split("],[") {
        let (header, b) = z.split_once(",[").unwrap();
        let q: Vec<u8> = header.split(',').map(|x| x.parse().unwrap()).collect();
        let (m, c) = b.split_once("],").unwrap();
        let w = m
            .split(',')
            .filter(|x| !x.is_empty())
            .fold(0u16, |w, x| w | (1 << x.parse::<u8>().unwrap()));
        let (n, d) = c.split_once(',').unwrap();
        assert!(source.insert((q[0], q[1], q[2], w), rat(n, d)).is_none());
    }
    assert_eq!(source.len(), 216712);
    let join: Value = serde_json::from_slice(&fs::read(&a[3]).unwrap()).unwrap();
    for (e, ix) in [(1, 0), (-1, 1)] {
        let mut out = source.clone();
        let mut orders = Vec::new();
        let roots = [
            (2, 8, -3 * e * inv(2)),
            (2, 3, 3 * e * inv(4)),
            (3, 7, e),
            (7, 8, 2 * e),
        ];
        for &(i, j, t) in &roots {
            let (z, k) = exp(&mul(&gs[i], &gs[j]), md(t), &out);
            out = z;
            orders.push(k);
        }
        let theta = theta_bank(&cp, e);
        let st: Value = serde_json::from_slice(&fs::read(&a[4 + ix]).unwrap()).unwrap();
        let den = inv(st["denominator"].as_i64().unwrap());
        let ref_theta: B<_, _> = st["rows"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| {
                (
                    (x[0].as_u64().unwrap() as u8, x[1].as_u64().unwrap() as u16),
                    md(x[2].as_i64().unwrap() * den),
                )
            })
            .collect();
        assert_eq!(theta, ref_theta);
        let ev = |x: &Value| rat(x[0].as_str().unwrap(), x[1].as_str().unwrap());
        let mut parts = B::<(u8, u16, u8, u8), i64>::new();
        let mut val = 0;
        let mut mutvac = 0;
        for (&(p, r, u, m), &v) in &out {
            let Some(&w) = theta.get(&(u, m)) else {
                continue;
            };
            let q = md(md(v * pow(inv(2), r as i64)) * sg((4 - r) as u32));
            if q != 0 {
                parts.insert((u, m, p, r), q);
            }
            let contribution = md(md(q * w) * pow(md(3 * inv(2)), p as i64));
            val = md(val + contribution);
            // Wrong right-vacuum convention: invert occupied-pair odd active phase.
            mutvac = md(mutvac + sg(u.count_ones()) * contribution);
        }
        let ref_parts: B<_, _> = join["results"][ix]["terms"]
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|x| {
                Some((
                    x["u"].as_u64()? as u8,
                    x["m"].as_u64()? as u16,
                    x["terms"].as_array()?,
                ))
            })
            .flat_map(|(u, m, t)| {
                t.iter().map(move |x| {
                    (
                        (
                            u,
                            m,
                            x[0].as_u64().unwrap() as u8,
                            x[1].as_u64().unwrap() as u8,
                        ),
                        ev(&x[2]),
                    )
                })
            })
            .filter(|(_, v)| *v != 0)
            .collect();
        assert_eq!(parts, ref_parts);
        assert_eq!(
            val,
            ev(&join["results"][ix]["at_seed_normal_plus_three_halves"])
        );
        assert_ne!(val, mutvac);
        println!(
            "{}",
            json!({"leg":e,"seed_rows":source.len(),"forward_nonzeros":out.len(),"root_nilpotence_orders":orders,"independent_theta_rows":theta.len(),"nonzero_scaled_terms_checked":parts.len(),"value_mod65521":val,"wrong_active_phase_mod65521":mutvac})
        );
    }
}
