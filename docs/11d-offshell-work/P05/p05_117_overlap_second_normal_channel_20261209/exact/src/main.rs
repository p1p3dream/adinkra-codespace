use num_bigint::BigInt as Z;
use num_integer::Integer;
use num_traits::Zero;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{array::from_fn, collections::HashMap as Map, fs, process::Command, time::Instant};
const C: i64 = 16 * 256 * 24 * 24 * 90;
fn pw(x: i64, n: usize) -> i64 {
    x.pow(n as u32)
}
fn fac(n: usize) -> i64 {
    (1..=n as i64).product()
}
fn bin(n: i64, k: usize) -> i64 {
    (0..k).map(|i| n - i as i64).product::<i64>() / fac(k)
}
fn zi(x: i64) -> Z {
    Z::from(x)
}
fn sign(p: u32) -> i64 {
    1 - 2 * (p % 2) as i64
}
fn h(i: usize) -> i64 {
    sign((i & 5).count_ones())
}
type M = [[i64; 16]; 16];
fn m(g: impl Fn(usize, usize) -> i64) -> M {
    from_fn(|i| from_fn(|j| g(i, j)))
}
fn mul(a: &M, b: &M) -> M {
    m(|i, j| (0..16).map(|k| a[i][k] * b[k][j]).sum())
}
fn osc(i: usize, u: u8) -> Option<(u8, i64)> {
    let b = 1 << i.min(15 - i);
    if (u & b != 0) != (i < 8) {
        None
    } else {
        Some((
            u ^ b,
            sign((u & (b - 1)).count_ones()) * if i < 8 { -2 * h(i) } else { 1 },
        ))
    }
}
type Adr = (u8, u8, u8, u16);
type Key = (u8, u8, u16, u16, u8);
fn add<K: std::hash::Hash + Eq>(b: &mut Map<K, Z>, k: K, v: Z) {
    *b.entry(k).or_default() += v
}
fn pin(file: &str, sha: &str) -> Vec<u8> {
    let b = fs::read(file).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), sha);
    b
}
struct Act {
    spin: Vec<Vec<(u8, i64)>>,
    ext: Vec<Vec<(usize, i64)>>,
}
impl Act {
    fn new(a: M) -> Self {
        let mut spin = vec![vec![]; 256];
        for u in 0..=255u8 {
            let mut row = Map::new();
            for i in 0..16 {
                for j in 0..16 {
                    if a[j][i] == 0 {
                        continue;
                    }
                    if let Some((v, d)) = osc(15 - i, u) {
                        if let Some((w, e)) = osc(j, v) {
                            *row.entry(w).or_default() += -a[j][i] * h(i) * d * e;
                        }
                    }
                }
            }
            for (w, c) in row {
                if c != 0 {
                    spin[w as usize].push((u, c));
                }
            }
        }
        let ext = (0..16)
            .map(|i| {
                (0..16)
                    .filter_map(|j| {
                        if a[i][j] != 0 {
                            Some((j, a[i][j]))
                        } else {
                            None
                        }
                    })
                    .collect()
            })
            .collect();
        Self { spin, ext }
    }
}
fn read(
    k: Adr,
    i: usize,
    j: usize,
    ac: &[Act; 2],
    cache: &mut Map<(Adr, usize, usize), Z>,
    data: &Map<Adr, Z>,
) -> Z {
    if i + j == 0 {
        return data.get(&k).cloned().unwrap_or_default();
    }
    if let Some(a) = cache.get(&(k, i, j)) {
        return a.clone();
    }
    let (n, r, u, m) = k;
    let (a, y, z) = if i > 0 { (0, i - 1, j) } else { (1, 0, j - 1) };
    let mut total = Z::zero();
    for &(v, c) in &ac[a].spin[u as usize] {
        total += read((n, r, v, m), y, z, ac, cache, data) * c;
    }
    for t in 0..16 {
        if m >> t & 1 == 0 {
            continue;
        }
        for &(o, c) in &ac[a].ext[t] {
            if t == o {
                total += read(k, y, z, ac, cache, data) * (4 * c);
            } else if m >> o & 1 == 0 {
                let lo = t.min(o);
                let hi = t.max(o);
                let sg = sign((m & (((1u16 << hi) - 1) ^ ((1u16 << (lo + 1)) - 1))).count_ones());
                total +=
                    read((n, r, u, m ^ (1 << t) ^ (1 << o)), y, z, ac, cache, data) * (4 * c * sg);
            }
        }
    }
    cache.insert((k, i, j), total.clone());
    total
}
fn lc(dx: usize, dy: usize, i: usize, j: usize, r: i64, c: i64, d: i64, q: i64) -> i64 {
    if i > dx || j > dy {
        return 0;
    }
    let mut total = 0;
    for n in 0..=(dx - i).min(dy - j) {
        total += bin(4 - r - j as i64, n)
            * pw(q, n)
            * bin(r - i as i64 - n as i64, dx - i - n)
            * pw(c, dx - i - n)
            * bin(4 - r - j as i64 - n as i64, dy - j - n)
            * pw(d, dy - j - n);
    }
    total * sign((dy + j) as u32)
}
fn main() {
    let ar: Vec<_> = std::env::args().collect();
    let pack = pin(
        &ar[1],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    pin(
        &ar[2],
        "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796",
    );
    let z = Command::new("gzip").args(["-cd", &ar[2]]).output().unwrap();
    assert!(z.status.success());
    let mut seed = Map::<Adr, (Z, Z)>::new();
    let mut sd = zi(1);
    let (_, v) = std::str::from_utf8(&z.stdout)
        .unwrap()
        .split_once("\"entries\":[[")
        .unwrap();
    for t in v.strip_suffix("]]}").unwrap().split("],[") {
        let (a, v) = t.split_once(",[").unwrap();
        let a: Vec<u8> = a.split(',').map(|x| x.parse().unwrap()).collect();
        if a[0] > 2 {
            continue;
        }
        let (w, v) = v.split_once("],").unwrap();
        let m = w
            .split(',')
            .filter(|t| !t.is_empty())
            .fold(0u16, |m, t| m | (1 << t.parse::<u8>().unwrap()));
        let (x, y) = v.split_once(',').unwrap();
        let x = x.parse::<Z>().unwrap();
        let y = y.parse::<Z>().unwrap();
        assert!(y > zi(0));
        sd = sd.lcm(&y);
        assert!(seed.insert((a[0], a[1], a[2], m), (x, y)).is_none());
    }
    let data: Map<Adr, Z> = seed
        .into_iter()
        .map(|(k, (x, y))| {
            let (d, r) = sd.div_rem(&y);
            assert!(r.is_zero());
            (k, x * d)
        })
        .collect();
    let det: Value = serde_json::from_slice(&pin(
        &ar[3],
        "526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b",
    ))
    .unwrap();
    let mut dd = zi(1);
    let rawdet: Vec<_> = det["literal_read"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| {
            let y = x[4].as_str().unwrap().parse::<Z>().unwrap();
            assert!(y > zi(0));
            dd = dd.lcm(&y);
            (
                (
                    x[0].as_u64().unwrap() as u8,
                    x[1].as_u64().unwrap() as u8,
                    x[2].as_u64().unwrap() as u16,
                    0,
                    0,
                ),
                x[3].as_str().unwrap().parse::<Z>().unwrap(),
                y,
            )
        })
        .collect();
    assert_eq!(rawdet.len(), 44);
    let base: Map<Key, Z> = rawdet
        .into_iter()
        .map(|(k, x, y)| {
            let (d, r) = dd.div_rem(&y);
            assert!(r.is_zero());
            (k, x * d)
        })
        .collect();
    let den = &sd * &dd * C;
    eprintln!(
        "seed_rows={} seed_lcm={} detector_lcm={} common_scale={} denominator={}",
        data.len(),
        sd,
        dd,
        C,
        den
    );
    let g: Vec<M> = (0..11)
        .map(|s| {
            m(|i, j| {
                let b = 72 + 2 * (1024 * s + 32 * i + j);
                i16::from_le_bytes([pack[b], pack[b + 1]]) as i64
            })
        })
        .collect();
    let op = |i, j| mul(&g[i], &g[j]);
    let zz = m(|_, _| 0);
    let mut axs = vec![(g[0], op(0, 7), m(|i, j| -op(0, 2)[i][j]), 0, 0)];
    for k in 2..=5 {
        for t in [-2, 2] {
            let a = m(|i, j| g[k][i][j] + t * g[k + 5][i][j]);
            let (u, v, c, d) = if k == 2 {
                (zz, zz, 1, t)
            } else {
                let (aa, b, dd, e) = (op(k, 7), op(7, k + 5), op(2, k), op(2, k + 5));
                (
                    m(|i, j| aa[i][j] - t * b[i][j]),
                    m(|i, j| dd[i][j] + t * e[i][j]),
                    0,
                    0,
                )
            };
            axs.push((a, u, v, c, d));
        }
    }
    let nodes: Vec<_> = (0..9)
        .flat_map(|i| {
            (i..9).flat_map(move |j| {
                if i == j {
                    vec![(i, j, 0)]
                } else {
                    vec![(i, j, 1), (i, j, -1)]
                }
            })
        })
        .collect();
    for ix in ar[4..].iter().map(|x| x.parse::<usize>().unwrap()) {
        let start = Instant::now();
        let (i, j, t) = nodes[ix];
        let (a, u, v, c, d) = axs[i];
        let (b, x, y, h0, k) = axs[j];
        let a = m(|i, j| a[i][j] + t * b[i][j]);
        let u = m(|i, j| u[i][j] + t * x[i][j]);
        let v = m(|i, j| v[i][j] + t * y[i][j]);
        let c = c + t * h0;
        let d = d + t * k;
        let q = mul(&a, &a)[0][0];
        let qp = q - c * d;
        let ac = [Act::new(u), Act::new(v)];
        let mut rail: [Vec<(usize, usize, i64)>; 2] = [vec![], vec![]];
        for i in 0..16 {
            for j in 0..16 {
                if a[i][j] != 0 {
                    rail[0].push((i, 15 - j, a[i][j] * h(j)));
                    rail[1].push((j, i, a[i][j]));
                }
            }
        }
        let mut cloud = base.clone();
        let mut sum: [Z; 3] = from_fn(|_| Z::zero());
        let mut cache = Map::new();
        for l in 0..=4usize {
            let mut nxt = Map::new();
            for (&(rt, uo, mo, word, nt), val) in &cloud {
                if val.is_zero() {
                    continue;
                }
                let down = nt as usize;
                let up = l - down;
                if word == 0 {
                    for n in 0..=2usize {
                        if down > 2 + n || up > 2 - n {
                            continue;
                        }
                        let ax = 2 + n - down;
                        let ay = 2 - n - up;
                        let r = rt as i64 + ax as i64 - ay as i64;
                        if !(0..=4).contains(&r) {
                            continue;
                        }
                        if r + 16 - mo.count_ones() as i64 != 5 + 2 * n as i64 {
                            continue;
                        }
                        let k = (n as u8, r as u8, uo, mo);
                        let mut ss = Z::zero();
                        for h0 in 0..=ax.min(ay) {
                            let z = match h0 {
                                0 => 90,
                                1 => -q * (180 + 30 * l as i64),
                                2 => q * q * (270 + 78 * l as i64 + 5 * l as i64 * (l as i64 - 1)),
                                _ => unreachable!(),
                            };
                            for i in 0..=ax - h0 {
                                for j in 0..=ay - h0 {
                                    let w = lc(ax - h0, ay - h0, i, j, r, c, d, qp);
                                    if w != 0 && z != 0 {
                                        let divisor =
                                            pw(2, l) * pw(4, i + j) * fac(l) * fac(i) * fac(j) * 90;
                                        assert_eq!(C % divisor, 0);
                                        ss += read(k, i, j, &ac, &mut cache, &data)
                                            * (z * w * (C / divisor));
                                    }
                                }
                            }
                        }
                        sum[n] += val * ss;
                    }
                }
                if l == 4 {
                    continue;
                }
                for railno in 0..2 {
                    for &(r, p, z) in &rail[railno] {
                        let bit = 1u16 << r;
                        if (mo & bit != 0) != (railno == 0) {
                            continue;
                        }
                        let mi = mo ^ bit;
                        let ext = sign((mi & (bit - 1)).count_ones());
                        let nt = nt + u8::from(railno == 0);
                        let term = val * (z * ext);
                        if word.count_ones() <= 3 - l as u32 {
                            let ui = uo ^ (1 << p.min(15 - p));
                            if let Some((vv, t)) = osc(p, ui) {
                                assert_eq!(vv, uo);
                                add(
                                    &mut nxt,
                                    (rt, ui, mi, word, nt),
                                    &term
                                        * t
                                        * sign(ui.count_ones())
                                        * if railno == 0 { -1 } else { 1 },
                                );
                            }
                        }
                        // Clifford exterior symbol of (old word)·(S_p Π). {S_p Π,S_q Π}=-2H_pq.
                        let base = term * sign(uo.count_ones());
                        let z = 1u16 << p;
                        if word & z == 0 && word.count_ones() + 1 <= 3 - l as u32 {
                            let sgn = sign(((word as u32) >> (p + 1)).count_ones());
                            add(&mut nxt, (rt, uo, mi, word | z, nt), &base * sgn);
                        }
                        let q = 15 - p;
                        let z = 1u16 << q;
                        if word & z != 0 {
                            let sgn = sign(((word as u32) >> (q + 1)).count_ones());
                            add(&mut nxt, (rt, uo, mi, word ^ z, nt), -h(p) * base * sgn);
                        }
                    }
                }
            }
            nxt.retain(|_, v| !v.is_zero());
            cloud = nxt;
        }
        println!(
            "{}",
            json!({"node":ix,"i":i,"j":j,"t":t,"q":q,"groups":sum.iter().map(ToString::to_string).collect::<Vec<_>>(),"denominator":den.to_string(),"elapsed_seconds":start.elapsed().as_secs_f64()})
        );
    }
}
