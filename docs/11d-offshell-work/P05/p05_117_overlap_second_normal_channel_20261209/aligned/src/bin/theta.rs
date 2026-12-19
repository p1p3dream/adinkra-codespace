use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{array::from_fn, collections::BTreeMap as B, env, fs, process::Command};
const P: i64 = 65521;
type Poly = B<(u8, u8, u8), i64>; // powers x,y,raw theta degree
fn f(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn pw(mut a: i64, mut b: i64) -> i64 {
    let mut z = 1;
    while b > 0 {
        if b & 1 == 1 {
            z = f(z * a)
        }
        a = f(a * a);
        b >>= 1;
    }
    z
}
fn inv(a: i64) -> i64 {
    assert_ne!(f(a), 0);
    pw(f(a), P - 2)
}
fn s(p: u32) -> i64 {
    1 - 2 * (p % 2) as i64
}
fn h(i: usize) -> i64 {
    s((i & 5).count_ones())
}
fn add<K: Ord + Copy>(r: &mut B<K, i64>, k: K, c: i64) {
    let x = r.entry(k).or_default();
    *x = f(*x + c);
    if *x == 0 {
        r.remove(&k);
    }
}
fn pin(path: &str, h: &str) -> Vec<u8> {
    let v = fs::read(path).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&v)), h);
    v
}
fn n(a: &str) -> i64 {
    if let Some(t) = a.strip_prefix('-') {
        return f(-n(t));
    }
    a.bytes().fold(0, |a, b| {
        assert!(b.is_ascii_digit());
        f(a * 10 + i64::from(b - b'0'))
    })
}
fn q(a: &str, b: &str) -> i64 {
    f(n(a) * inv(n(b)))
}
fn par(i: u16) -> i64 {
    s(i.count_ones())
}
fn dual(m: u16) -> i64 {
    let mut c = 1;
    let mut r = 65535u16;
    for i in (0..16).rev() {
        let b = 1 << i;
        if m & b != 0 {
            c *= par(r & (b - 1));
            r ^= b;
        }
    }
    c
}
#[derive(Clone)]
struct Pair {
    i: usize,
    rad: [usize; 2],
    up: [i64; 2],
    dn: [i64; 2],
}
fn masks(j: &Pair, m: u16) -> u8 {
    ((m >> j.rad[0] & 1) | ((m >> j.rad[1] & 1) << 1)) as u8
}
fn phase(p: &[Pair], u: u8, m: u16) -> (i64, [u8; 8]) {
    let rad = !m;
    let mut slots = Vec::new();
    let mut b = [0; 8];
    let mut re = 0usize;
    let mut prefix = 0usize;
    let mut previous = 0usize;
    for j in p {
        let ma = masks(j, rad);
        for i in 0..2 {
            if ma >> i & 1 != 0 {
                slots.push(j.rad[i]);
            }
        }
        prefix += ma.count_ones() as usize;
        let ui = (u >> j.i & 1) as usize;
        b[j.i] = ((previous + prefix) % 2) as u8;
        re += ui * prefix;
        previous += ui;
    }
    for i in 0..slots.len() {
        for j in i + 1..slots.len() {
            re += usize::from(slots[i] > slots[j]);
        }
    }
    (dual(m) * s(re as u32), b)
}
fn emb(b: u8, u: u8, h: i64) -> Vec<(u8, i64)> {
    match (b, u) {
        (0, 0) => vec![(0, 1), (3, h)],
        (0, 1) => vec![(1, -2 * h)],
        (1, 0) => vec![(2, 2 * h)],
        (1, 1) => vec![(0, -2 * h), (3, 2)],
        _ => unreachable!(),
    }
}
fn proj(b: u8, u: u8, h: i64, a: u8) -> i64 {
    match (b, u, a) {
        (0, 0, 0) => inv(2),
        (0, 0, 3) => h * inv(2),
        (1, 1, 0) => -h * inv(4),
        (1, 1, 3) => inv(4),
        (0, 1, 1) => -h * inv(2),
        (1, 0, 2) => h * inv(2),
        _ => 0,
    }
}
fn raw(j: &Pair, raw: u8) -> B<(u8, u8, u8), i64> {
    let mut row = B::from([((0u8, 0u8, 0u8), 1)]);
    for i in 0..4 {
        if raw >> i & 1 == 0 {
            continue;
        }
        let mut z = B::new();
        let alt = if i < 2 { i + 2 } else { i - 2 };
        let (dx, dy, w) = if i < 2 {
            (1, 0, j.dn[i])
        } else {
            (0, 1, j.up[i - 2])
        };
        for ((m, x, y), v) in row {
            for (k, a, b, c) in [(i, 0, 0, 1), (alt, dx, dy, w)] {
                let bit = 1u8 << k;
                if m & bit != 0 {
                    continue;
                }
                add(
                    &mut z,
                    (m | bit, x + a, y + b),
                    v * c * s((m >> (k + 1)).count_ones()),
                );
            }
        }
        row = z;
    }
    row
}
type Local = B<(u8, u8, u8, u8, u8), Poly>;
fn local(j: &Pair) -> Local {
    let mut o = Local::new();
    let h = h(j.i);
    for b in 0..2 {
        for u in 0..2 {
            for v in 0..2 {
                for r in 0..4 {
                    for (mask, a) in emb(b, u, h) {
                        let rawmask = r | (mask << 2);
                        for ((q, x, y), c) in raw(j, rawmask) {
                            let d = proj(b, v, h, q >> 2);
                            if d != 0 {
                                add(
                                    o.entry((b, u, v, r, q & 3)).or_default(),
                                    (x, y, rawmask.count_ones() as u8),
                                    a * c * d,
                                )
                            }
                        }
                    }
                }
            }
        }
    }
    o
}
fn block_product(
    p: &[Pair],
    tables: &[Local],
    u: u8,
    m: u16,
    v: u8,
    z: u16,
    dmax: u8,
    umax: u8,
) -> Poly {
    let (a, pa) = phase(p, u, m);
    let (b, pb) = phase(p, v, z);
    let mut ans = Poly::from([((0, 0, 0), a * b)]);
    let half = inv(2);
    for j in p {
        let i = j.i;
        let mut t = Poly::new();
        let u = u >> i & 1;
        let v = v >> i & 1;
        let r = masks(j, !m);
        let z = masks(j, !z);
        for b in 0..2 {
            if let Some(row) = tables[i].get(&(b, u, v, r, z)) {
                let sign = s(u32::from(b * (pa[i] + pb[i])));
                for (&key, &q) in row {
                    add(&mut t, key, sign * half * q);
                }
            }
        }
        let mut out = Poly::new();
        for ((a, b, n), v) in &ans {
            for ((x, y, k), w) in &t {
                if a + x <= dmax && b + y <= umax {
                    add(&mut out, (a + x, b + y, n + k), v * w);
                }
            }
        }
        ans = out;
        if ans.is_empty() {
            break;
        }
    }
    ans
}
fn matrices(g: &[u8]) -> Vec<[[i64; 16]; 16]> {
    let raw = |a: usize, i: usize, j: usize| {
        let k = 72 + 2 * (1024 * a + 32 * i + j);
        i16::from_le_bytes(g[k..k + 2].try_into().unwrap()) as i64
    };
    std::iter::once((0, 0, 0))
        .chain((2..6).flat_map(|i| [(i, i + 5, -2), (i, i + 5, 2)]))
        .map(|(a, b, d)| from_fn(|i| from_fn(|j| raw(a, i, j) + d * raw(b, i, j))))
        .collect()
}
fn pairs(a: &[[i64; 16]; 16]) -> Vec<Pair> {
    let col = |j: usize| {
        let v: Vec<_> = (0..16).filter(|&i| a[i][j] != 0).collect();
        assert_eq!(v.len(), 1);
        v[0]
    };
    (0..8)
        .map(|i| {
            let j = 15 - i;
            let rad = [col(i), col(j)];
            assert_ne!(a[i][rad[0]], 0);
            assert_ne!(a[j][rad[1]], 0);
            Pair {
                i,
                rad,
                up: [a[i][rad[0]], a[j][rad[1]]],
                dn: [a[rad[0]][i], a[rad[1]][j]],
            }
        })
        .collect()
}
fn bin(n: u8, k: u8) -> i64 {
    if k > n {
        return 0;
    }
    (1..=k).fold(1, |z, i| z * i64::from(n + 1 - i) / i64::from(i))
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 5);
    let g = pin(
        &a[1],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    let mat = matrices(&g);
    if a[2] == "--requests" {
        let ax = a[3].parse::<usize>().unwrap();
        let p = pairs(&mat[ax]);
        let tab: Vec<_> = p.iter().map(local).collect();
        for line in fs::read_to_string(&a[4])
            .unwrap()
            .lines()
            .filter(|x| !x.starts_with('#') && !x.trim().is_empty())
        {
            let [u, m, v, z, d, e]: [u16; 6] = line
                .split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            let poly = block_product(&p, &tab, u as u8, m, v as u8, z, d as u8, e as u8);
            for ((x, y, k), value) in poly {
                println!("{line}\t{x}\t{y}\t{k}\t{value}")
            }
        }
        return;
    }
    let det: Value = serde_json::from_slice(&pin(
        &a[2],
        "526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b",
    ))
    .unwrap();
    let detector: Vec<_> = det["literal_read"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| {
            (
                x[0].as_u64().unwrap() as u8,
                x[1].as_u64().unwrap() as u8,
                x[2].as_u64().unwrap() as u16,
                q(x[3].as_str().unwrap(), x[4].as_str().unwrap()),
            )
        })
        .collect();
    let p = pairs(&mat[1]);
    let tab: Vec<_> = p.iter().map(local).collect();
    let seed = pin(
        &a[3],
        "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796",
    );
    drop(seed);
    let raw = Command::new("gzip").args(["-cd", &a[3]]).output().unwrap();
    assert!(raw.status.success());
    let mut sums = [0; 5];
    let aligned = a[4] == "--aligned-all";
    let branches = [
        (0, 0, 0, 2),
        (0, 1, 1, 1),
        (0, 2, 2, 0),
        (1, 2, 0, 1),
        (1, 3, 1, 0),
        (2, 4, 0, 0),
    ];
    let mut totals = [0i64; 6];
    let mut seen = 0usize;
    for t in std::str::from_utf8(&raw.stdout)
        .unwrap()
        .split_once("\"entries\":[[")
        .unwrap()
        .1
        .strip_suffix("]]}")
        .unwrap()
        .split("],[")
    {
        let (h, t) = t.split_once(",[").unwrap();
        if !aligned && !h.starts_with("2,") {
            continue;
        }
        let h: Vec<u8> = h.split(',').map(|x| x.parse().unwrap()).collect();
        if h[0] > 2 {
            continue;
        }
        let (w, t) = t.split_once("],").unwrap();
        let m = w
            .split(',')
            .filter(|x| !x.is_empty())
            .fold(0u16, |m, x| m | (1 << x.parse::<u8>().unwrap()));
        let (aa, b) = t.split_once(',').unwrap();
        let v = q(aa, b);
        for &(r, u, z, w) in &detector {
            if aligned {
                for (bi, &(k, d, b, n)) in branches.iter().enumerate() {
                    if k != h[0]
                        || (z & !m).count_ones() > u32::from(d)
                        || (m & !z).count_ones() > u32::from(b)
                    {
                        continue;
                    }
                    let raw = block_product(&p, &tab, h[2], m, u, z, d, b);
                    for ((x, y, theta_degree), c) in raw {
                        let dx = d - x;
                        let dy = b - y;
                        if i64::from(h[1]) - i64::from(r) != i64::from(dx) - i64::from(dy) {
                            continue;
                        }
                        let lambda =
                            f(bin(h[1], dx) * bin(4 - h[1], dy) * pw(f(-2), i64::from(dy)));
                        let e = 4 + i64::from(theta_degree);
                        let scale = match n {
                            0 => 1,
                            1 => e,
                            2 => f(e * (e + 2) * inv(2)),
                            _ => unreachable!(),
                        };
                        totals[bi] =
                            f(totals[bi] + f(v * w) * f(c * lambda * scale) * s(u32::from(b)));
                    }
                }
                continue;
            }
            if r > h[1] || m & !z != 0 {
                continue;
            }
            let l = h[1] - r;
            if l > 4 {
                continue;
            }
            let j = 4 - l;
            if z.count_ones() != m.count_ones() + u32::from(j) {
                continue;
            }
            let p0 = block_product(&p, &tab, h[2], m, u, z, j, 0);
            let c = p0
                .iter()
                .filter(|((x, y, _), _)| *x == j && *y == 0)
                .fold(0, |a, (_, b)| f(a + b));
            sums[j as usize] = f(sums[j as usize] + f(f(v * w) * c) * bin(h[1], l));
            seen += 1;
        }
    }
    if aligned {
        let total = f(totals.iter().sum());
        println!(
            "{}",
            json!({"scope":"one raw aligned cubature node, not Reynolds scalar","branches":branches,"values_mod65521":totals,"sum_mod65521":total})
        );
        return;
    }
    let ex: Value = serde_json::from_slice(&fs::read(&a[4]).unwrap()).unwrap();
    let decode = |x: &str| {
        if let Some((a, b)) = x.split_once('/') {
            q(a, b)
        } else {
            n(x)
        }
    };
    let expected: Vec<i64> = ex["by_theta_rail_count"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| decode(x.as_str().unwrap()))
        .collect();
    assert_eq!(sums.as_slice(), expected);
    println!(
        "{}",
        json!({"schema":"p05-four-mode-theta-block-v1","prime":P,"scope":"independent aligned-axis k2 theta block validation against exact signed Wick route","evaluated_filtered_pairs":seen,"by_theta_rail_count":sums,"sum":f(sums.iter().sum())})
    );
}
