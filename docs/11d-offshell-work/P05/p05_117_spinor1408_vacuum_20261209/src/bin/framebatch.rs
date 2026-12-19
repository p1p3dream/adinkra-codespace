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
// Only signed, source-qualified templates are allowed. The old two rails are carried
// verbatim if this template is in their span; no old physical scan is launched.
type Src = (i8, u16, u8, i8);
fn addscaled(o: &mut F<Src, i64>, a: &F<Src, i64>, x: i64) {
    for (&k, &v) in a {
        ins(o, k, m(x * v))
    }
}
fn basis(v: &F<Src, i64>, b: &[(Src, F<Src, i64>)]) -> (Vec<i64>, F<Src, i64>) {
    let mut z = v.clone();
    let mut h = vec![];
    for (k, d) in b {
        let a = z.get(k).copied().unwrap_or(0);
        h.push(a);
        addscaled(&mut z, d, -a)
    }
    (h, z)
}
fn tokens(l: &str) -> Vec<&str> {
    l.split_whitespace().collect()
}
fn src(k: &[&str]) -> (Src, i64) {
    let e: i8 = k[0].parse().unwrap();
    assert!(e == 1 || e == -1);
    let w: u16 = k[1].parse().unwrap();
    assert!([0, 2, 4, 6, 8].contains(&w.count_ones()));
    let a: i8 = k[3].parse().unwrap();
    assert!((-1..9).contains(&a));
    let c: i64 = k[4].parse().unwrap();
    assert!((1..Q).contains(&c));
    ((e, w, k[2].parse().unwrap(), a), c)
}
fn main() {
    let a = std::env::args().collect::<Vec<_>>();
    assert_eq!(
        a.len(),
        9,
        "framebatch TABLE SEED OLD_TRANSPORT BATCH_RECEIPT TEMPLATE TEMPLATE_SHA NEW_RAIL_COUNT OUTPUT_STENCIL_DIRECTORY"
    );
    let tab: Tab = serde_json::from_slice(&pin(&a[1], TABLES)).unwrap();
    let old = String::from_utf8(pin(
        &a[3],
        "112dfb2600e75db943343d1b0dbf190ca5cc13c04e6bc00e48357e51be98a8bf",
    ))
    .unwrap();
    let rawb = fs::read(&a[4]).unwrap();
    let bh = sha(&rawb);
    let frozen = bh == "77f5afd67160481fa84909b01ed2ffc848d28b52ee2a09897224afc44c957ee5";
    if frozen {
        assert_eq!(
            a[6],
            "bf731cc53a182bf0822e07ec97a6b452431b7c62e14a3c9bcbea855b4e905613"
        );
    }
    let fresh = frozen || bh == "34c67e0af2406848b2751b17ca7166a2e6deb44ffa446e79a619aef3ff92aed5";
    let oldb: Value = if fresh {
        let sites: Vec<_> = std::str::from_utf8(&rawb)
            .unwrap()
            .lines()
            .map(|l| {
                let v: Vec<u8> = l.split_whitespace().map(|s| s.parse().unwrap()).collect();
                json!({"raw_r_t_u":v})
            })
            .collect();
        assert_eq!(sites.len(), if frozen { 8 } else { 24 });
        json!({"sites":sites})
    } else {
        assert_eq!(
            bh,
            "911f75b448938f7dcfe7e3eb62fc1bfbb9d4cc7c12cc25576e58d165b9926bd4"
        );
        let d: Value = serde_json::from_slice(&rawb).unwrap();
        assert_eq!(d["transport_sha"], sha(old.as_bytes()));
        d
    };
    let s = String::from_utf8(pin(&a[5], &a[6])).unwrap();
    let mut cols = B::<String, F<Src, i64>>::new();
    for l in s.lines().skip(1) {
        let f = tokens(l);
        assert_eq!(f.len(), 6);
        let (k, x) = src(&f[1..]);
        assert!(
            cols.entry(f[0].to_owned())
                .or_default()
                .insert(k, x)
                .is_none()
        );
    }
    assert_eq!(cols.len(), a[7].parse::<usize>().unwrap());
    let mut legacy = [F::default(), F::default()];
    for l in old.lines().skip(1) {
        let (k, x) = src(&tokens(l));
        assert!(legacy[usize::from(k.0 > 0)].insert(k, x).is_none());
    }
    let mut piv = vec![];
    let mut mult = vec![];
    for q in &legacy {
        let k = *q.keys().min().unwrap();
        let x = q[&k];
        let mut d = F::default();
        addscaled(&mut d, q, inv(x));
        piv.push((k, d));
        mult.push(inv(x));
    }
    let cover = std::env::var("P05_VERIFIED_VACUUM24").ok().map(|path| {
        assert!(fresh);
        js(
            &path,
            "3c0768909741a80b6d5989af1a55b535a3f79222858dba9c632240bf956e0f58",
        )
    });
    let mut residual = vec![];
    let mut metadata = vec![];
    for (id, q) in &cols {
        let (h, z) = if fresh {
            (vec![0, 0], q.clone())
        } else {
            basis(q, &piv)
        };
        let coeff = [m(h[0] * mult[0]), m(h[1] * mult[1])];
        metadata.push(json!({"id":id,"prior_two_coefficients":coeff,"remaining_support":z.len()}));
        residual.push((coeff, z));
    }
    let target = std::path::Path::new(&a[8]);
    assert!(!target.exists());
    fs::create_dir(target).unwrap();
    let mut nt = Native::default();
    let doc: Value = serde_json::from_slice(&gz(&a[2], SEED)).unwrap();
    let raw: Vec<(i64, u8, u8, Vec<u8>, Number, Number)> =
        serde_json::from_value(doc["entries"].clone()).unwrap();
    assert_eq!(raw.len(), 216712);
    for (o, r, u, b, x, y) in raw {
        let mask = b.iter().fold(0u16, |s, &j| s | (1 << j));
        assert_eq!(2 * o, i64::from(r) + 16 - i64::from(mask.count_ones()) - 5);
        nt.seed
            .entry((r, u, fd(mask)))
            .or_default()
            .push((mask, m(read_mod(&x) * inv(read_mod(&y)))));
    }
    let mut cache = F::<K, i64>::default();
    let mut sites = vec![];
    for (i, row) in oldb["sites"].as_array().unwrap().iter().enumerate() {
        let (r, l, u) = (
            n(&row["raw_r_t_u"][0]) as u8,
            n(&row["raw_r_t_u"][1]) as u8,
            n(&row["raw_r_t_u"][2]) as u8,
        );
        assert!([1, 3].contains(&r));
        let mut values = vec![];
        let mut hashes = vec![];
        let mut lens = vec![];
        let mut visits = 0;
        let mut ward_cache = F::default();
        for (j, (coef, temp)) in residual.iter().enumerate() {
            let mut leaves = Lf::default();
            for (&(eps, mask, w, a), &x) in temp {
                let pred = l ^ fd(mask);
                let Some((end, v)) = entry(mask as usize, pred as usize) else {
                    continue;
                };
                assert_eq!(end, l as usize);
                let outer = m(m(x * v) * m(sg(pred.count_ones()) * inv(2)));
                let k = (r, pred, u, w);
                let base = ward_cache
                    .entry((a, k))
                    .or_insert_with(|| tab.one(a as i64, k));
                for (&k, &b) in base.iter() {
                    let z = m(outer * b);
                    ins(&mut leaves, k, z);
                    let (k1, ph) = tab.ctr(k);
                    ins(&mut leaves, k1, m(z * m(eps as i64 * C * ph)));
                    visits += 1;
                }
            }
            let mut so: Vec<_> = leaves.into_iter().collect();
            so.sort_unstable_by_key(|x| x.0);
            let mut bytes = vec![];
            let mut v = if fresh {
                0
            } else {
                m(coef[0] * n(&row["new_minus_plus"][0]) + coef[1] * n(&row["new_minus_plus"][1]))
            };
            for &((rr, tt, uu, w), x) in &so {
                bytes.extend([rr, tt, uu, w]);
                bytes.extend((x as u16).to_le_bytes());
                v = m(v + x * *cache
                    .entry((rr, tt, uu, w))
                    .or_insert_with(|| nt.read((rr, tt, uu, w))));
            }
            hashes.push(sha(&bytes));
            lens.push(so.len());
            values.push(v);
            fs::write(target.join(format!("{i}-{j}.bin")), bytes).unwrap();
        }
        let vac = if let Some(v) = &cover {
            assert_eq!(v["source_rows"][i], json!([r, l, u]));
            json!([v["matrix"][i][0], v["matrix"][i][1]])
        } else if fresh {
            let k = (r, l, u, 128);
            let (km, fac) = tab.ctr(k);
            let y = sg(l.count_ones());
            json!([
                m(y * *cache.entry(k).or_insert_with(|| nt.read(k))),
                m(m(y * C * fac) * *cache.entry(km).or_insert_with(|| nt.read(km)))
            ])
        } else {
            row["old_two_rational"].clone()
        };
        sites.push(json!({"site":[r,l,u],"old_two":vac,"prior_j2":row["new_minus_plus"],"new":values,"new_residual_rail_hashes":hashes,"new_residual_rail_lengths":lens,"ward_visits":visits}));
    }
    println!(
        "{}",
        json!({"seed":SEED,"prime":Q,"template":a[6],"prior_batch":sha(&fs::read(&a[4]).unwrap()),"new_map_reductions":metadata,"sites":sites,"new_unique_leaf_values":cache.len(),"contributing_visits":nt.hits,"scope":"supported common source templates on fixed list of necessary pole rows; no conclusion without checking minor"})
    );
}
