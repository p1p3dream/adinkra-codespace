use num_bigint::BigInt;
use num_rational::BigRational as Q;
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap as Map, env, fs, process::Command};
type M = [[i64; 32]; 32];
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
type K = (u8, u8, u8, u16);
type Row = Map<K, Q>;
struct Act {
    n: M,
    st: Vec<Map<u8, Q>>,
}
impl Act {
    fn new(n: M) -> Self {
        let mut st = vec![Map::new(); 256];
        for v in 0..=255u8 {
            for (u, c) in spin(&n, v) {
                st[u as usize].insert(v, c);
            }
        }
        Self { n, st }
    }
    fn back(&self, x: Row) -> Row {
        let mut y = Row::new();
        for ((p, r, u, m), x) in x {
            for (&v, a) in &self.st[u as usize] {
                put(&mut y, (p, r, v, m), a * &x);
            }
            for i in 0..16 {
                if m >> i & 1 == 0 {
                    continue;
                }
                for j in 0..16 {
                    let c = self.n[i][j];
                    if c == 0 {
                        continue;
                    }
                    if i == j {
                        put(&mut y, (p, r, u, m), q(c) * &x);
                    } else if m >> j & 1 == 0 {
                        put(
                            &mut y,
                            (p, r, u, m ^ (1 << i) ^ (1 << j)),
                            q(c * sg_between(m, i, j)) * &x,
                        );
                    }
                }
            }
        }
        y
    }
}
enum Axis {
    Scale(i64),
    Arc(Act, Act, i64),
}
fn merge(r: &mut Row, a: Row, c: Q) {
    for (k, v) in a {
        put(r, k, &c * v);
    }
}
fn weights(a: &Axis, k: K, j: (u8, u8)) -> Row {
    let (p, r, _, m) = k;
    assert!(r <= 4 && p <= 7);
    if u32::from(r) + 16 - m.count_ones() != 5 + 2 * u32::from(p) {
        return Row::new();
    }
    let r = i64::from(r);
    let d = 4 - r;
    let unit = || Row::from([(k, q(1))]);
    let mut out = Row::new();
    match (a, j) {
        (_, (0, 0)) => out = unit(),
        (Axis::Scale(s), j) => {
            let z = match j {
                (1, 0) => r,
                (0, 1) => s * d,
                (2, 0) => r * (r - 1) / 2,
                (1, 1) => r * d * s,
                _ => panic!("unsupported jet"),
            };
            put(&mut out, k, q(z));
        }
        (Axis::Arc(r, _, _), (1, 0)) => out = r.back(unit()),
        (Axis::Arc(_, p, _), (0, 1)) => merge(&mut out, p.back(unit()), q(-1)),
        (Axis::Arc(r, _, _), (2, 0)) => merge(&mut out, r.back(r.back(unit())), q(1) / q(2)),
        (Axis::Arc(r, p, c), (1, 1)) => {
            put(&mut out, k, q(c * d));
            merge(&mut out, p.back(r.back(unit())), q(-1));
        }
        _ => panic!("unsupported jet"),
    }
    out
}
fn ops(gs: &[M], flip: bool) -> Vec<Axis> {
    let rt = |i, j| mul(&gs[i], &gs[j]);
    let make = |mut r: M, p: M, c| {
        if flip {
            r = mat(|i, j| r[j][i]);
        }
        Axis::Arc(Act::new(r), Act::new(p), c)
    };
    let t = rt(0, 2);
    let mut o = vec![
        make(rt(0, 7), mat(|i, j| -t[i][j]), 1),
        Axis::Scale(-2),
        Axis::Scale(2),
    ];
    for i in 3..=5 {
        for d in [-2, 2] {
            let (r, a, p, b) = (rt(i, 7), rt(7, i + 5), rt(2, i), rt(2, i + 5));
            o.push(make(
                mat(|i, j| r[i][j] - d * a[i][j]),
                mat(|i, j| p[i][j] + d * b[i][j]),
                d,
            ));
        }
    }
    o
}
fn main() {
    use std::collections::BTreeSet as Set;
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 4);
    let g = pin(
        &a[1],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    assert_eq!(&g[..8], b"SQPGATE1");
    let gs: Vec<_> = (0..11)
        .map(|i| {
            mat(|j, k| {
                let p = 72 + 2 * (1024 * i + 32 * j + k);
                i16::from_le_bytes([g[p], g[p + 1]]) as i64
            })
        })
        .collect();
    let o = ops(&gs, false);
    if a[2] == "--synthetic" {
        let q = ops(&gs, true);
        let mut changed = 0;
        let mut checks = 0;
        for i in 0..9 {
            for u in [0, 1, 128, 255] {
                for m in [32767, 65279] {
                    for j in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1)] {
                        let k = (0, 4, u, m);
                        changed += usize::from(weights(&o[i], k, j) != weights(&q[i], k, j));
                        checks += 1;
                    }
                }
            }
        }
        assert!(changed != 0);
        println!("synthetic stencil cells {checks}, wrong R transpose detected {changed}, seed_opened=false");
        return;
    }
    let requests = fs::read_to_string(&a[3]).unwrap();
    let mut rows = Vec::new();
    let mut need = Set::new();
    for l in requests
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
    {
        let [i, p, r, u, m, x, y]: [u16; 7] = l
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        let to = |a: u16| u8::try_from(a).unwrap();
        let row = weights(&o[i as usize], (to(p), to(r), to(u), m), (to(x), to(y)));
        need.extend(row.keys().copied());
        rows.push((l, row));
    }
    let mut data = Map::new();
    if !need.is_empty() {
        pin(
            &a[2],
            "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796",
        );
        let raw = Command::new("gzip").args(["-cd", &a[2]]).output().unwrap();
        assert!(raw.status.success());
        let (_, v) = std::str::from_utf8(&raw.stdout)
            .unwrap()
            .split_once("\"entries\":[[")
            .unwrap();
        for z in v.strip_suffix("]]}").unwrap().split("],[") {
            let (h, v) = z.split_once(",[").unwrap();
            let a: Vec<u8> = h.split(',').map(|x| x.parse().unwrap()).collect();
            let (w, t) = v.split_once("],").unwrap();
            let m = w
                .split(',')
                .filter(|q| !q.is_empty())
                .fold(0u16, |v, t| v | (1 << t.parse::<u8>().unwrap()));
            let k = (a[0], a[1], a[2], m);
            if need.contains(&k) {
                let (x, y) = t.split_once(',').unwrap();
                assert!(data
                    .insert(
                        k,
                        Q::new(x.parse::<BigInt>().unwrap(), y.parse::<BigInt>().unwrap())
                    )
                    .is_none());
            }
        }
    }
    eprintln!(
        "requests={} source_union={} literal_hits={}",
        rows.len(),
        need.len(),
        data.len()
    );
    for (l, row) in rows {
        let v = row
            .iter()
            .filter_map(|(k, w)| data.get(k).map(|c| w * c))
            .fold(q(0), |a, b| a + b);
        println!("{l}\t{}\t{}", v.numer(), v.denom());
    }
}
