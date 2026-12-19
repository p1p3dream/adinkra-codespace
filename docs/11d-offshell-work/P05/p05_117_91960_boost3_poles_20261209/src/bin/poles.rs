#![allow(dead_code, unused_imports)]
use rustc_hash::FxHashMap as F;
use serde_json::{Number, Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap as B, fs, process::Command, time::Instant};
const Q: i64 = 65521;
const C: i64 = 41224;
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
const SEED: &str = "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796";
const TABLES: &str = "7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1";
const VAC: &str = "ca624ad77977ed6604d189dea8cfdc02bef2217b97a45dd9f676e731a4ffc045";
const ROW: &str = "1d7fbb5a4b61e0af2e9b74625ef9b90fb2a1c5012c2e3310c9cf1d114d0d031c";
const COR: &str = "e3c7099cac6ec08898e9479df34a3b633fc9b5d1800152c31c7f3f817402c5ab";
const OP: &str = "5258072b97b6015bc31b588141b3ca7922991cd9a46d096350a8371b0306c083";
type Row = F<(u8, u16), i64>;
type Bank = F<(u8, u8, u16), i64>;
fn m(x: i64) -> i64 {
    x.rem_euclid(Q)
}
fn inv(v: i64) -> i64 {
    pow(v, Q - 2)
}
fn pow(v: i64, mut e: i64) -> i64 {
    let (mut a, mut b) = (m(v), 1);
    assert_ne!(a, 0);
    while e != 0 {
        if e & 1 == 1 {
            b = m(a * b)
        }
        a = m(a * a);
        e >>= 1;
    }
    b
}
fn sg(c: u32) -> i64 {
    1 - 2 * (c & 1) as i64
}
fn ins<K: std::hash::Hash + Eq>(z: &mut F<K, i64>, k: K, x: i64) {
    use std::collections::hash_map::Entry;
    match z.entry(k) {
        Entry::Occupied(mut e) => {
            let a = m(*e.get() + x);
            if a == 0 {
                e.remove();
            } else {
                *e.get_mut() = a;
            }
        }
        Entry::Vacant(e) => {
            let a = m(x);
            if a != 0 {
                e.insert(a);
            }
        }
    }
}
fn sha(x: &[u8]) -> String {
    format!("{:x}", Sha256::digest(x))
}
fn pin(p: &str, h: &str) -> Vec<u8> {
    let x = fs::read(p).unwrap();
    assert_eq!(sha(&x), h, "{p}");
    x
}
fn js(p: &str, h: &str) -> Value {
    serde_json::from_slice(&pin(p, h)).unwrap()
}
fn gz(p: &str, h: &str) -> Vec<u8> {
    pin(p, h);
    let b = Command::new("gzip").args(["-dc", p]).output().unwrap();
    assert!(b.status.success());
    b.stdout
}
fn n(x: &Value) -> i64 {
    x.as_i64().unwrap()
}
fn read_mod(x: &Number) -> i64 {
    let t = x.to_string();
    t.trim_start_matches('-').bytes().fold(0, |v, b| {
        assert!(b.is_ascii_digit());
        m(v * 10 + i64::from(b - b'0'))
    }) * if t.starts_with('-') { -1 } else { 1 }
}
fn g(i: u8, w: u8) -> Option<(u8, i64)> {
    let j = i.min(15 - i);
    let b = 1u8 << j;
    if (w & b != 0) != (i < 8) {
        return None;
    }
    let s = sg((w & (b - 1)).count_ones());
    Some((
        w ^ b,
        if i < 8 {
            2 * sg((j & 5).count_ones()) * s
        } else {
            s
        },
    ))
}
fn gpre(i: u8, w: u8) -> Option<(u8, i64)> {
    let (v, _) = g(15 - i, w)?;
    let (k, x) = g(i, v).unwrap();
    assert_eq!(k, w);
    Some((v, x))
}
fn toggle(pos: u8, mask: u16) -> i64 {
    sg((mask & ((1u16 << pos) - 1)).count_ones())
}
fn literal_step(z: Row, i: u8, upar: u8, is_dual: bool, root: i64, transpose: bool) -> Row {
    let p = if is_dual { 15 - i } else { i };
    let j = 15 - p;
    let fac = if is_dual { inv(4 * H[i as usize]) } else { 1 };
    let mut r = Row::default();
    for ((w, b), x) in z {
        let s = sg(w.count_ones() + u32::from(upar));
        let y = m(x * fac);
        if (b & (1 << p) != 0) == transpose {
            ins(&mut r, (w, b ^ (1 << p)), y * s * toggle(p, b));
        }
        if (b & (1 << j) == 0) == transpose {
            ins(
                &mut r,
                (w, b ^ (1 << j)),
                y * s * toggle(j, b) * H[p as usize],
            );
        }
        if let Some((v, g0)) = if transpose { gpre(p, w) } else { g(p, w) } {
            ins(&mut r, (v, b), y * g0 * root * if is_dual { -1 } else { 1 });
        }
    }
    r
}
fn entry(word: usize, w0: usize) -> Option<(usize, i64)> {
    let mut ord = [0usize; 16];
    let mut n = 0;
    for b in 0..8 {
        for j in [b, 15 - b] {
            if word & (1 << j) != 0 {
                ord[n] = j;
                n += 1;
            }
        }
    }
    let mut k = 0;
    for i in 0..n {
        for j in i + 1..n {
            if ord[i] > ord[j] {
                k += 1;
            }
        }
    }
    let mut s = if k % 2 == 0 { 1 } else { -1 };
    let mut w = w0;
    for b in (0..8).rev() {
        let h = H[b];
        let occ = (w >> b) & 1;
        match ((word >> b) & 1, (word >> (15 - b)) & 1) {
            (1, 1) => s *= h * (1 - 2 * occ as i64),
            (1, 0) => {
                if occ == 0 {
                    return None;
                }
                s *= 2 * h * sg((w & ((1 << b) - 1)).count_ones());
                w ^= 1 << b;
            }
            (0, 1) => {
                if occ != 0 {
                    return None;
                }
                s *= sg((w & ((1 << b) - 1)).count_ones());
                w ^= 1 << b;
            }
            _ => (),
        }
    }
    for _ in 0..n {
        s = m(s * 2 * C);
    }
    Some((w, m(s)))
}
use serde::Deserialize;
type K = (u8, u8, u8, u8); // grade, t, u, compact input
type Lf = F<K, i64>;
type S = Vec<(usize, i64)>;
#[derive(Deserialize)]
struct Act {
    right: Vec<(usize, usize, i64)>,
    w: Vec<S>,
}
#[derive(Deserialize)]
struct Tab {
    center: Vec<Vec<(u8, i64)>>,
    primitive: Vec<Vec<S>>,
    actions: Vec<Act>,
    comp: Vec<Vec<S>>,
}
impl Tab {
    fn prim(&self, i: usize, t: u8, u: u8, mut f: impl FnMut(u8, u8, i64)) {
        if i < 16 {
            for &(s, x) in &self.primitive[i][t as usize] {
                f(s as u8, u, x)
            }
        } else {
            for &(s, x) in &self.primitive[i][u as usize] {
                f(t, s as u8, m(x * sg(t.count_ones())))
            }
        }
    }
    fn op(&self, a: usize, (r, t, u, w): K, k: i64, o: &mut Lf) {
        let ac = &self.actions[a];
        if a >= 9 {
            for &(w1, x) in &ac.w[w as usize] {
                ins(o, (r, t, u, w1 as u8), m(k * x));
            }
        }
        let s = if a >= 9 { -k } else { k };
        for &(i, l, x) in &ac.right {
            self.prim(i, t, u, |t0, u0, v| {
                self.prim(l, t0, u0, |t1, u1, y| {
                    ins(o, (r, t1, u1, w), m(m(s * x) * m(v * y)))
                })
            });
        }
    }
    fn one(&self, a: i64, k: K) -> Lf {
        let mut o = Lf::default();
        if a < 0 {
            ins(&mut o, k, 1);
            return o;
        }
        self.op(a as usize, k, 1, &mut o);
        for (n, rr) in [i16::from(k.0) + 1, i16::from(k.0) - 1]
            .into_iter()
            .enumerate()
        {
            if !(0..=4).contains(&rr) {
                continue;
            }
            let kk = (rr as u8, k.1, k.2, k.3);
            for &(j, x) in &self.comp[a as usize][n] {
                match j {
                    36 => ins(&mut o, kk, m(x * (4 - rr as i64))),
                    37 => ins(&mut o, kk, m(x * rr as i64)),
                    _ => self.op(9 + j, kk, x, &mut o),
                }
            }
        }
        o
    }
    fn ctr(&self, (r, t, u, w): K) -> (K, i64) {
        let (t1, ts) = self.center[1][u as usize];
        let (u1, us) = self.center[2][t as usize];
        let (w1, ws) = self.center[3][w as usize];
        let fac = m(m(sg(u32::from(r) + t.count_ones() * u.count_ones())
            * pow(-C, i64::from(t.count_ones() + u.count_ones())))
            * m(m(ts * us) * ws));
        ((4 - r, t1, u1, w1), fac)
    }
}
#[derive(Default)]
struct Native {
    seed: F<(u8, u8, u8), Vec<(u16, i64)>>,
    rows: F<(u8, u8), F<u16, i64>>,
    hits: u64,
    miss: u64,
}
fn fd(m: u16) -> u8 {
    m as u8 ^ ((m >> 8) as u8).reverse_bits()
}
impl Native {
    fn read(&mut self, (r, t, u, w): K) -> i64 {
        let p = (u.count_ones() % 2) as u8;
        let Some(items) = self.seed.get(&(r, u, t ^ w)) else {
            return 0;
        };
        let q = self.rows.entry((t, p)).or_insert_with(|| {
            let mut q = Row::from_iter([((t, 0), 1)]);
            for b in 0..8 {
                for i in [b, 15 - b] {
                    q = literal_step(literal_step(q, i, p, true, C, true), i, p, false, C, true);
                }
            }
            q.into_iter()
                .map(|((w, m), v)| {
                    assert_eq!(w, t ^ fd(m));
                    (m, v)
                })
                .collect()
        });
        let mut z = 0;
        for &(k, v) in items {
            if let Some(&h) = q.get(&k) {
                z = m(z + h * v);
                self.hits += 1
            } else {
                self.miss += 1
            }
        }
        z
    }
}
#[path = "../../../p05_117_spinor1408_vacuum_transport_20261209/src/vacuum_factor.rs"]
mod vf;
use std::collections::BTreeSet;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert_eq!(a.len(), 8, "poles TABLES SEED SITES TRANSPORT TSHA NATIVE_RECEIPT RSHA");
    let tab: Tab = serde_json::from_slice(&pin(&a[1], TABLES)).unwrap();
    let sb = fs::read(&a[3]).unwrap();
    let sites: Vec<[u16; 4]> = std::str::from_utf8(&sb)
        .unwrap()
        .lines()
        .map(|s| {
            s.split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap()
        })
        .collect();
    assert_eq!(sites.iter().collect::<BTreeSet<_>>().len(), sites.len());
    assert!(!sites.is_empty());
    assert_eq!(sha(&sb),"1547cec29aba0d301051e6cef5654f1f48f3b0bfbb8b2c47590800e84d5dea2c");
    assert_eq!(sites.len(),8);
    assert!(sites.iter().all(|&[r,t,u,dual]|r<=2&&t<256&&u<256&&[1].contains(&(u32::from(r)+16-dual.count_ones()))));
    let src = String::from_utf8(pin(&a[4], &a[5])).unwrap();
    let mut lines = src.lines();
    assert_eq!(
        lines.next(),
        Some("map_id\tepsilon\tpair_mask\tw\tderivative\tcoefficient_mod_65521")
    );
    let mut cols = B::<String, B<(i8, u16, u8, i8), i64>>::new();
    for l in lines {
        let f: Vec<_> = l.split('\t').collect();
        let [name, e, mask, w, d, y]: [&str; 6] = f.try_into().unwrap();
        let e: i8 = e.parse().unwrap();
        let mask: u16 = mask.parse().unwrap();
        let d: i8 = d.parse().unwrap();
        let y: i64 = y.parse().unwrap();
        assert!(
            [1, 3, 5, 7].contains(&mask.count_ones())
                && e.abs() == 1
                && (-1..=8).contains(&d)
                && (1..Q).contains(&y)
        );
        assert!(
            cols.entry(name.to_string())
                .or_default()
                .insert((e, mask, w.parse().unwrap(), d), y)
                .is_none()
        );
    }
    let nr:Value=serde_json::from_slice(&pin(&a[6],&a[7])).unwrap();
    let mut zeros=vec![];
    let all=nr["maps"].as_array().unwrap();
    for m in all {
        let name=m["map_id"].as_str().unwrap();
        let term=m["terms"].as_u64().unwrap();
        if term==0 {assert!(!cols.contains_key(name));cols.insert(name.to_string(),B::new());zeros.push(name);}
        else {assert!(cols.contains_key(name));}
    }
    assert_eq!(all.len(),cols.len());
    let labels: Vec<_> = cols.keys().collect();
    let ncol = labels.len();
    assert!([2, 8, 16, 24].contains(&ncol));
    if zeros.len()==ncol {
        let matrix=vec![vec![0;ncol];sites.len()];
        println!("{}",json!({"prime":Q,"columns":labels,"rows":sites,"matrix":matrix,"transport_sha":a[5],"sites_sha":sha(&sb),"native_receipt_sha":a[7],"structural_zero_maps":zeros,"boost":-3,"seed":SEED,"tables":TABLES,"chart_values":0,"ordered_projector_terms":0,"structural_zero_only":true,"physical_reads":0}));
        return;
    }
    let doc: Value = serde_json::from_slice(&gz(&a[2], SEED)).unwrap();
    let entries: Vec<(i64, u8, u8, Vec<u8>, Number, Number)> =
        serde_json::from_value(doc["entries"].clone()).unwrap();
    assert_eq!(entries.len(), 216712);
    let mut nt = Native::default();
    for (o, r, u, ix, v, den) in entries {
        let mut mask = 0u16;
        for i in ix {
            assert!(i < 16 && mask >> i & 1 == 0);
            mask |= 1 << i;
        }
        assert_eq!(2 * o, i64::from(r) + 16 - i64::from(mask.count_ones()) - 5);
        let den = read_mod(&den);
        assert_ne!(m(den), 0);
        nt.seed
            .entry((r, u, fd(mask)))
            .or_default()
            .push((mask, m(read_mod(&v) * inv(den))));
    }
    let mut chart = F::<K, i64>::default();
    let mut ward = F::<(i8, i8, K), i64>::default();
    let mut top = vf::VacuumFactor::default();
    let mut matrix = vec![];
    for (ix, &[r, t, u, dual]) in sites.iter().enumerate() {
        assert!(r <= 4 && [1].contains(&(u32::from(r) + 16 - dual.count_ones())));
        let (r, t, u) = (r as u8, u8::try_from(t).unwrap(), u8::try_from(u).unwrap());
        let mut row = vec![];
        for q in cols.values() {
            let mut sum = 0;
            for (&(e, word, w, d), &x) in q {
                let pre = t ^ fd(word);
                let Some((dest, s)) = entry(word.into(), pre.into()) else {
                    continue;
                };
                assert_eq!(dest, t as usize);
                let ratio = if dual == 65535 {
                    sg(pre.count_ones())
                } else {
                    top.eval(pre, (u.count_ones() % 2) as u8, dual)
                };
                if ratio == 0 {
                    continue;
                }
                let k = (r, pre ^ fd(dual), u, w);
                let val = *ward.entry((d, e, k)).or_insert_with(|| {
                    let mut z = 0;
                    for (h, v) in tab.one(d.into(), k) {
                        let (hc, sc) = tab.ctr(h);
                        let va = *chart.entry(h).or_insert_with(|| nt.read(h));
                        let vc = *chart.entry(hc).or_insert_with(|| nt.read(hc));
                        z = m(z + v * m(va + m(i64::from(e) * C * sc) * vc));
                    }
                    m(z * ((Q + 1) / 2))
                });
                sum = m(sum + m(x * s) * m(ratio * val));
            }
            row.push(sum);
        }
        matrix.push(row);
        eprintln!("1144 row {}/{} complete", ix + 1, sites.len());
    }
    println!(
        "{}",
        json!({"prime":Q,"columns":labels,"rows":sites,"matrix":matrix,"transport_sha":a[5],"sites_sha":sha(&sb),"native_receipt_sha":a[7],"structural_zero_maps":zeros,"boost":-3,"seed":SEED,"tables":TABLES,"chart_values":chart.len(),"ordered_projector_terms":nt.hits,"scope":"necessary boost-minus3 marked 91960 poles only; literal geometry and characteristic-zero lifting audited separately"})
    );
}
