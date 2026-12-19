use serde::Deserialize;
use serde_json::json;
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap as Map, BTreeSet, HashMap},
    env, fs,
    time::Instant,
};
mod vacuum_factor;
const P: i64 = 65521;
const C: i64 = 41224;
const HALF: i64 = (P + 1) / 2;
const H: [i64; 8] = [1, -1, 1, -1, -1, 1, -1, 1];
type Key = [u8; 4];
type Row = Map<Key, i64>;
type Sparse = Vec<(usize, i64)>;
#[derive(Deserialize)]
struct Act {
    right: Vec<(usize, usize, i64)>,
    w: Vec<Sparse>,
}
#[derive(Deserialize)]
struct Tables {
    center: Vec<Vec<(u8, i64)>>,
    primitive: Vec<Vec<Sparse>>,
    actions: Vec<Act>,
    comp: Vec<Vec<Sparse>>,
}
fn hash(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn exact(path: &str, sha: &str) -> Vec<u8> {
    let b = fs::read(path).unwrap();
    assert_eq!(hash(&b), sha);
    b
}
fn f(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn sg(i: u32) -> i64 {
    if i & 1 == 0 { 1 } else { -1 }
}
fn add(row: &mut Row, k: Key, v: i64) {
    let z = f(row.get(&k).copied().unwrap_or(0) + v);
    if z == 0 {
        row.remove(&k);
    } else {
        row.insert(k, z);
    }
}
fn gamma(i: usize, w: u8) -> Option<(u8, i64)> {
    let bit = i.min(15 - i);
    let b = 1 << bit;
    let present = w & b != 0;
    if present != (i < 8) {
        return None;
    }
    Some((
        w ^ b,
        sg((w & (b - 1)).count_ones()) * if i < 8 { 2 * H[bit] } else { 1 },
    ))
}
fn two(i: usize, j: usize, w: u8) -> i64 {
    let seq = |i, j| {
        gamma(j, w)
            .and_then(|(w, z)| gamma(i, w).map(|(_, y)| z * y))
            .unwrap_or(0)
    };
    f(f((2 * C) * (2 * C)) * f((seq(i, j) - seq(j, i)) * HALF))
}
fn antisym(labels: &mut [usize], depth: usize, sign: i64, w: u8) -> i64 {
    if depth == labels.len() {
        let mut r = w;
        let mut z = sign;
        for &i in labels.iter().rev() {
            let Some((s, c)) = gamma(i, r) else { return 0 };
            r = s;
            z *= c;
        }
        return z;
    }
    let mut out = 0;
    for j in depth..labels.len() {
        labels.swap(depth, j);
        out += antisym(labels, depth + 1, if depth == j { sign } else { -sign }, w);
        labels.swap(depth, j);
    }
    out
}
fn charge_alt(mask: u16, w: u8) -> i64 {
    let mut labels: Vec<_> = (0..16).filter(|&i| mask >> i & 1 != 0).collect();
    let (exp, fac) = match labels.len() {
        2 => (2, 2),
        4 => (4, 24),
        _ => panic!(),
    };
    let val = antisym(&mut labels, 0, 1, w);
    assert_eq!(
        val % fac,
        0,
        "exterior gamma weight not integral at {mask} {w}"
    );
    let outer = (0..exp).fold(1, |z, _| f(2 * C * z));
    f(outer * (val / fac))
}
fn fold(mask: u16) -> u8 {
    (mask as u8) ^ ((mask >> 8) as u8).reverse_bits()
}
#[derive(Default)]
struct Exterior {
    memo: HashMap<(u16, u8), i64>,
}
impl Exterior {
    fn unscaled(&mut self, mask: u16, w: u8) -> i64 {
        if mask == 0 {
            return 1;
        }
        if let Some(&v) = self.memo.get(&(mask, w)) {
            return v;
        }
        let mut remaining = mask;
        let mut sign = 1;
        let mut num = 0;
        while remaining != 0 {
            let i = remaining.trailing_zeros() as usize;
            remaining &= remaining - 1;
            let sub = mask ^ (1 << i);
            let middle = w ^ fold(sub);
            if let Some((out, c)) = gamma(i, middle) {
                assert_eq!(out, w ^ fold(mask));
                num += sign * c * self.unscaled(sub, w);
            }
            sign = -sign;
        }
        let div = i64::from(mask.count_ones());
        assert_eq!(num % div, 0);
        let val = num / div;
        self.memo.insert((mask, w), val);
        val
    }
    fn charge(&mut self, mask: u16, w: u8) -> i64 {
        let outer = (0..mask.count_ones()).fold(1, |z, _| f(2 * C * z));
        f(outer * self.unscaled(mask, w))
    }
}
fn recurrence_control() -> (usize, usize, usize) {
    let mut exact = Exterior::default();
    let mut checks = [0; 2];
    for mask in 0..=u16::MAX {
        let k = mask.count_ones();
        if ![2, 4].contains(&k) {
            continue;
        }
        for w in 0..=u8::MAX {
            assert_eq!(exact.charge(mask, w), charge_alt(mask, w));
            checks[usize::from(k == 4)] += 1;
        }
    }
    assert_eq!(checks, [30720, 465920]);
    for n in [6, 8] {
        let mask = (1u16 << n) - 1;
        let w = mask as u8;
        let mut expect = 1;
        let mut state = w;
        for i in (0..n).rev() {
            let (s, c) = gamma(i, state).unwrap();
            state = s;
            expect *= c;
        }
        assert_eq!(exact.unscaled(mask, w), expect);
        assert_eq!(exact.unscaled(mask, 0), 0);
    }
    (checks[0], checks[1], exact.memo.len())
}
impl Tables {
    fn primitive_row(&self, i: usize, t: u8, u: u8) -> Vec<(u8, u8, i64)> {
        let left = i < 16;
        self.primitive[i][usize::from(if left { t } else { u })]
            .iter()
            .map(|&(v, x)| {
                if left {
                    (v as u8, u, x)
                } else {
                    (t, v as u8, f(x * sg(t.count_ones())))
                }
            })
            .collect()
    }
    fn spin(&self, a: usize, k: Key) -> Row {
        let [r, t, u, w] = k;
        let mut out = Row::new();
        if a >= 9 {
            for &(v, x) in &self.actions[a].w[usize::from(w)] {
                add(&mut out, [r, t, u, v as u8], x);
            }
        }
        let sign = if a >= 9 { -1 } else { 1 };
        for &(i, j, x) in &self.actions[a].right {
            for (t0, u0, y) in self.primitive_row(i, t, u) {
                for (t1, u1, z) in self.primitive_row(j, t0, u0) {
                    add(&mut out, [r, t1, u1, w], sign * f(x * y) * z);
                }
            }
        }
        out
    }
    fn derivative(&self, a: i64, k: Key) -> Row {
        if a < 0 {
            return Row::from([(k, 1)]);
        }
        let a = a as usize;
        let mut out = self.spin(a, k);
        for (direction, g) in [1, -1].into_iter().enumerate() {
            let r = i64::from(k[0]) + g;
            if !(0..=4).contains(&r) {
                continue;
            }
            let mut row = k;
            row[0] = r as u8;
            for &(b, p) in &self.comp[a][direction] {
                if b < 36 {
                    for (q, x) in self.spin(b + 9, row) {
                        add(&mut out, q, p * x);
                    }
                } else {
                    assert!(b == 36 || b == 37);
                    add(&mut out, row, p * if b == 36 { 4 - r } else { r });
                }
            }
        }
        out
    }
    fn center(&self, [r, t, u, w]: Key) -> (Key, i64) {
        let (v, x) = self.center[1][usize::from(u)];
        let (s, y) = self.center[2][usize::from(t)];
        let (p, z) = self.center[3][usize::from(w)];
        let mut coeff = f(x * y * z);
        for _ in 0..t.count_ones() + u.count_ones() {
            coeff = f(-C * coeff);
        }
        coeff = f(coeff * sg(u32::from(r) + t.count_ones() * u.count_ones()));
        ([4 - r, v, s, p], coeff)
    }
}
#[derive(Clone, Copy)]
struct Entry {
    rail: usize,
    mask: u16,
    w: u8,
    a: i64,
    coeff: i64,
}
fn main() {
    let a: Vec<_> = env::args().collect();
    if a.get(1).is_some_and(|s| s == "--creator-check") {
        assert_eq!(a.len(), 2);
        let start = Instant::now();
        let (j2, j4, cache) = recurrence_control();
        println!(
            "{}",
            json!({"j2_permutation_checks":j2,"j4_permutation_checks":j4,"j6_j8_signed_and_zero_controls":4,"memo_subproblems":cache,"elapsed_us":start.elapsed().as_micros(),"seed_reads":0})
        );
        return;
    }
    assert!(
        (3..=6).contains(&a.len()),
        "TABLES TRANSPORT [OPTIONAL_TRIPLES_FILE [NEW_EXPORT_DIR [ACTUAL_EIGHT_MAP_SHA]]]"
    );
    let tab: Tables = serde_json::from_slice(&exact(
        &a[1],
        "7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1",
    ))
    .unwrap();
    let hom = a.len() == 6;
    let frozen = hom && a[5] == "bf731cc53a182bf0822e07ec97a6b452431b7c62e14a3c9bcbea855b4e905613";
    let buf = exact(
        &a[2],
        a.get(5)
            .map(String::as_str)
            .unwrap_or("112dfb2600e75db943343d1b0dbf190ca5cc13c04e6bc00e48357e51be98a8bf"),
    );
    let tf = std::str::from_utf8(&buf).unwrap();
    assert_eq!(
        tf.lines().next().unwrap(),
        if hom {
            "map_id\tepsilon\tpair_mask\tw\tderivative\tcoefficient_mod_65521"
        } else {
            "epsilon\tpair_mask\tw\tderivative\tcoefficient_mod_65521"
        }
    );
    let mut grouped = Map::<&str, Vec<Entry>>::new();
    for (name, entry) in tf.lines().skip(1).map(|l| {
        let (name, row) = if hom {
            l.split_once('\t').unwrap()
        } else {
            ("", l)
        };
        assert!(
            name.bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
        );
        let xs: Vec<i64> = row.split('\t').map(|v| v.parse().unwrap()).collect();
        let [e, mask, w, d, coeff]: [i64; 5] = xs.try_into().unwrap();
        assert!(
            [-1, 1].contains(&e)
                && (0..256).contains(&w)
                && (-1..9).contains(&d)
                && (1..P).contains(&coeff)
        );
        let mask = u16::try_from(mask).unwrap();
        assert!([2, 4, 6, 8].contains(&mask.count_ones()) || frozen && mask == 0);
        (
            name,
            Entry {
                rail: usize::from(e > 0),
                mask,
                w: w as u8,
                a: d,
                coeff,
            },
        )
    }) {
        grouped.entry(name).or_default().push(entry);
    }
    let degrees: BTreeSet<_> = grouped
        .values()
        .flat_map(|e| e.iter().map(|v| v.mask.count_ones()))
        .collect();
    if frozen {
        assert_eq!(degrees, BTreeSet::from([0, 2, 4, 6, 8]));
        assert_eq!(grouped.keys().copied().collect::<Vec<_>>(), ["f0", "f1"]);
    } else {
        assert_eq!(degrees.len(), 1);
    }
    let degree = if frozen { 0 } else { *degrees.first().unwrap() };
    let j4 = degree == 4;
    if frozen {
        assert_eq!(grouped["f0"].len(), 250769);
        assert_eq!(grouped["f1"].len(), 250691);
    } else if hom {
        let groups = grouped.len();
        assert!(match degree {
            2 => groups == 8,
            4 => [2, 13].contains(&groups),
            6 => [2, 12].contains(&groups),
            8 => [2, 5].contains(&groups),
            _ => false,
        });
    } else {
        assert_eq!(degree, 2);
        assert_eq!(grouped[""].len(), 2392);
    }
    for i in 0..16 {
        for j in i + 1..16 {
            for w in 0..=255 {
                assert_eq!(charge_alt((1 << i) | (1 << j), w), two(i, j, w));
            }
        }
    }
    let sites: Vec<(u8, u8, u8, u16)> = if a.len() >= 4 {
        fs::read_to_string(&a[3])
            .unwrap()
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(|l| {
                let x: Vec<u16> = l.split_whitespace().map(|s| s.parse().unwrap()).collect();
                assert!([3, 4].contains(&x.len()));
                (
                    x[0].try_into().unwrap(),
                    x[1].try_into().unwrap(),
                    x[2].try_into().unwrap(),
                    *x.get(3).unwrap_or(&u16::MAX),
                )
            })
            .collect()
    } else {
        vec![(3, 22, 0, u16::MAX), (3, 24, 1, u16::MAX)]
    };
    assert!(!sites.is_empty() && sites.len() <= 40);
    let export = a.get(4).map(|s| {
        let p = std::path::Path::new(s);
        fs::create_dir(p).unwrap();
        p
    });
    let start = Instant::now();
    let mut results = vec![];
    let mut seen = BTreeSet::new();
    let mut cached = Map::new();
    let mut recurrence = Exterior::default();
    let mut vacuum = vacuum_factor::VacuumFactor::default();
    for (r, t, u, m) in sites {
        assert!(
            [1, 3].contains(&(u32::from(r) + 16 - m.count_ones())) && seen.insert((r, t, u, m))
        );
        if m != u16::MAX {
            assert_eq!((t.count_ones() + u.count_ones() + m.count_ones()) % 2, 1);
        }
        for (&name, list) in &grouped {
            let s = Instant::now();
            let mut straight = [Row::new(), Row::new()];
            let mut parents = 0;
            for e in list {
                let tp = t ^ (e.mask as u8) ^ ((e.mask >> 8) as u8).reverse_bits();
                let charge =
                    *cached
                        .entry((e.mask, tp))
                        .or_insert_with(|| match e.mask.count_ones() {
                            0 => 1,
                            2 | 4 => charge_alt(e.mask, tp),
                            6 | 8 => recurrence.charge(e.mask, tp),
                            _ => panic!(),
                        });
                if charge == 0 {
                    continue;
                }
                parents += 1;
                let k0 = tp ^ vacuum_factor::fold(m);
                let ratio = if m == u16::MAX {
                    sg(tp.count_ones())
                } else {
                    vacuum.eval(tp, (u.count_ones() % 2) as u8, m)
                };
                if ratio == 0 {
                    continue;
                }
                let fac = f(f(e.coeff * charge) * ratio);
                for (k, w) in tab.derivative(e.a, [r, k0, u, e.w]) {
                    add(&mut straight[e.rail], k, fac * w);
                }
            }
            let mut signed = [Row::new(), Row::new()];
            for sign in 0..2 {
                let e = 2 * sign as i64 - 1;
                for (&k, &x) in &straight[sign] {
                    let (j, s) = tab.center(k);
                    add(&mut signed[sign], k, HALF * x);
                    add(&mut signed[sign], j, f(HALF * x) * f(e * C * s));
                }
            }
            let canonical = |o: &Row| {
                let mut b = Vec::with_capacity(o.len() * 6);
                for (k, &x) in o {
                    b.extend(k);
                    b.extend((x as u16).to_le_bytes());
                }
                b
            };
            let bytes = signed.each_ref().map(canonical);
            let mfrag = if m == u16::MAX {
                String::new()
            } else {
                format!("-m{m}")
            };
            let names = ["minus", "plus"].map(|rail| {
                if hom {
                    format!("{r}-{t}-{u}{mfrag}-{name}-{rail}.bin")
                } else {
                    format!("{r}-{t}-{u}{mfrag}-{rail}.bin")
                }
            });
            if let Some(dir) = export {
                for (name, buf) in names.iter().zip(&bytes) {
                    fs::write(dir.join(name), buf).unwrap();
                }
            }
            let mut j = json!({"r_t_u":[r,t,u],"parents":parents,"minus_plus_lengths":signed.each_ref().map(|x|x.len()),"minus_plus_hash":bytes.each_ref().map(|b|hash(b)),"minus_plus_export":export.map(|_|names),"source_elapsed_us":s.elapsed().as_micros()});
            if hom {
                j["map_id"] = json!(name);
            }
            if m != u16::MAX {
                j["dual_mask"] = json!(m);
                j["raw_d"] = json!(u32::from(r) + 16 - m.count_ones());
            }
            results.push(j);
        }
    }
    println!(
        "{}",
        json!({"prime":P,"transport_sha":hash(&buf),"creator_grade":if frozen{None}else{Some(degree)},"creator_grades":degrees,"frozen_two":frozen,"independent_j2_synthetic_checks":30720,"quartet_permutations_per_word":if j4||frozen{24}else{0},"cached_words":cached.len(),"recurrence_subproblems":recurrence.memo.len(),"results":results,"source_elapsed_us":start.elapsed().as_micros(),"seed_reads":0,"canonical_format":"sorted [r,t,u,w] bytes then coefficient u16 LE, no zeros"})
    );
}
