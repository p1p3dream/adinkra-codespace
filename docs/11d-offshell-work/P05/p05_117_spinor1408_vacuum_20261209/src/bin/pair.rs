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
fn row0(t: u8, u: u8, w: u8) -> Row {
    let mut z = Row::from_iter([((t, 0), 1)]);
    for a in 0..8 {
        for i in [a, 15 - a] {
            z = literal_step(literal_step(z, i, u, true, C, true), i, u, false, C, true);
        }
        z.retain(|(v, _), _| (v ^ w) & (1 << a) == 0);
    }
    assert!(z.keys().all(|(v, _)| *v == w));
    z
}
fn vacuum_embed(t: u8, upar: u8) -> Row {
    let key = |w: u8, b: u16| (w, b);
    let mut z = Row::from_iter([(key(t, 0), 1)]);
    let mut cur: Vec<(u8, u16)> = vec![(t, 0)];
    // Generate support with recurrence on mask degree, expanding only predecessors
    // that can contribute. Coefficients from all admissible predecessors are merged.
    for _n in 1..=16 {
        let mut next = Row::default();
        for &(w, b) in &cur {
            let x = z[&(w, b)];
            for i in 0..16u8 {
                let p = 15 - i;
                // Use least occupied i in the destination so each equation is unique.
                let i_mask = 1u16 << i;
                if b < i_mask * 1 && b != 0 {
                    continue;
                } // precise least-bit test below
                if b & i_mask != 0 || (b != 0 && b.trailing_zeros() < u32::from(i)) {
                    continue;
                }
                if let Some((v, gv)) = g(p, w) {
                    let dest = b | i_mask;
                    let coeff = m(C
                        * gv
                        * x
                        * sg(v.count_ones() + u32::from(upar))
                        * toggle(i, b)
                        * H[p as usize]);
                    ins(&mut next, (v, dest), coeff);
                }
            }
        }
        // A creator in B_i contributes from two lower theta degrees, including a second creator.
        for (&(w, b), &x) in &z {
            if b.count_ones() + 2 != _n {
                continue;
            }
            for i in 0..16u8 {
                let p = 15 - i;
                let ni = 1u16 << i;
                let np = 1u16 << p;
                if b & (ni | np) != 0 || (b | np).trailing_zeros() < u32::from(i) {
                    continue;
                }
                let src_out = b | np;
                let coeff = -x * toggle(p, b) * toggle(i, src_out) * H[p as usize];
                ins(&mut next, (w, b | ni | np), coeff);
            }
        }
        cur = next.keys().copied().collect();
        for (k, x) in next {
            assert!(z.insert(k, x).is_none());
        }
    }
    for j in 0..16 {
        assert!(
            literal_step(z.clone(), j, upar, true, C, false).is_empty(),
            "vacuum embedding B{j}"
        );
    }
    z
}
type Cache = F<(u8, u8, u8), Row>;
fn atom(seed: &Bank, cache: &mut Cache, w: u8, t: u8, u: u8, r: u8) -> i64 {
    let z = cache
        .entry((w, t, (u.count_ones() % 2) as u8))
        .or_insert_with(|| row0(t, (u.count_ones() % 2) as u8, w));
    m(z.iter()
        .map(|((_, mask), v)| v * seed.get(&(r, u, *mask)).copied().unwrap_or(0))
        .sum())
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let tab = js(&args[1], TABLES);
    let doc: Value = serde_json::from_slice(&gz(&args[2], SEED)).unwrap();
    let raw: Vec<(i64, u8, u8, Vec<u8>, Number, Number)> =
        serde_json::from_value(doc["entries"].clone()).unwrap();
    let mut seed = Bank::default();
    for (o, r, u, b, x, y) in raw {
        let mask = b.iter().fold(0u16, |s, &j| s | (1 << j));
        assert_eq!(2 * o, r as i64 + 16 - i64::from(mask.count_ones()) - 5);
        ins(&mut seed, (r, u, mask), read_mod(&x) * inv(read_mod(&y)));
    }
    let ctl: Value = serde_json::from_slice(&fs::read(&args[3]).unwrap()).unwrap();
    let prior = n(&ctl["physical_native_top"]);
    assert_eq!(prior, 43446);
    let f = |j: usize, i: u8| {
        let z = &tab["center"][j][usize::from(i)];
        (n(&z[0]) as u8, n(&z[1]))
    };
    let mut cache = Cache::default();
    let mut base = None;
    let mut accepted = vec![];
    let mut cnt = 0;
    let pilot = (3u8, 22u8, 0u8);
    let seq = std::iter::once(pilot).chain(
        (0..4u8)
            .flat_map(|u| (0..=255u8).flat_map(move |t| [1, 3].map(|r| (r, t, u))))
            .filter(|&q| q != pilot),
    );
    let start = Instant::now();
    for tup in seq {
        cnt += 1;
        let (r, t, u) = tup;
        let (t1, ts) = f(1, u);
        let (u1, us) = f(2, t);
        let (w1, ws) = f(3, 128);
        let phase = m(sg(u32::from(r))
            * pow(-C, (t.count_ones() + u.count_ones()) as i64)
            * sg(t.count_ones() * u.count_ones()));
        let fac = m(m(m(phase * ts) * us) * ws);
        let migrated = atom(&seed, &mut cache, w1, t1, u1, 4 - r);
        let ctr = m(migrated * fac);
        let straight = if tup == pilot {
            n(&ctl["theta_zero"])
        } else {
            atom(&seed, &mut cache, 128, t, u, r)
        };
        let det = if let Some((a, b)) = base {
            m(a * ctr - b * straight)
        } else {
            0
        };
        if tup != pilot && det == 0 {
            continue;
        }
        let unit = *vacuum_embed(t, u.count_ones() as u8 % 2)
            .get(&(t, u16::MAX))
            .expect("supported top");
        assert_ne!(unit, 0);
        let (x, y) = (m(unit * straight), m(unit * ctr));
        if tup == pilot {
            assert_eq!(x, prior);
            base = Some((x, y))
        }
        accepted.push(json!({"r":r,"t":t,"u":u,"native_exterior_mask":65535,"raw_count":r,"original_w":128,"migrated_r_t_u_w":[4-r,t1,u1,w1],"raw_migrated_theta0":migrated,"center_migration_factor":fac,"original_theta0":straight,"unit_vacuum_top":unit,"top_pair":[x,y]}));
        if tup != pilot {
            let ans = m(det * unit);
            assert_ne!(ans, 0);
            println!(
                "{}",
                json!({"prime":Q,"rows":accepted,"determinant":ans,"coordinates_considered":cnt,"cached_functionals":cache.len(),"post_load_ms":start.elapsed().as_millis(),"interpretation":"Fock0 pair at two necessary coordinates; center formula requires source audit; no full membership"})
            );
            return;
        }
    }
    println!(
        "{}",
        json!({"rows":accepted,"coordinates_considered":cnt,"cap":"predeclared u<4 complete; no further reads","new_pivot":false})
    );
}
