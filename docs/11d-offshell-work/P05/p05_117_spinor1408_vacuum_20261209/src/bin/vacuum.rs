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
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let input: Value = serde_json::from_slice(&fs::read(&args[2]).unwrap()).unwrap();
    assert_eq!(input["exact_compact_highest_mask"], 128);
    assert_eq!(input["exact_orbit_dimension"], 128);
    let doc: Value = serde_json::from_slice(&gz(&args[1], SEED)).unwrap();
    let raw: Vec<(i64, u8, u8, Vec<u8>, Number, Number)> =
        serde_json::from_value(doc["entries"].clone()).unwrap();
    assert_eq!(raw.len(), 216712);
    let mut seed = Bank::default();
    for (o, r, u, b, x, y) in raw {
        let mask = b.iter().fold(0u16, |s, &j| {
            assert!(j < 16 && s & (1 << j) == 0);
            s | (1 << j)
        });
        assert_eq!(2 * o, i64::from(r) + 16 - i64::from(mask.count_ones()) - 5);
        ins(&mut seed, (r, u, mask), read_mod(&x) * inv(read_mod(&y)));
    }
    let mut reads = 0;
    // Disjoint new input w=128; first nonzero in declared u,t,r order. No center or pole evaluation.
    for u in 0..=255u8 {
        for t in 0..=255u8 {
            let row = row0(t, u.count_ones() as u8 % 2, 128);
            for r in 0..5u8 {
                reads += 1;
                let z = m(row
                    .iter()
                    .map(|((_, mask), v)| v * seed.get(&(r, u, *mask)).copied().unwrap_or(0))
                    .sum());
                if z != 0 {
                    println!(
                        "{}",
                        json!({"prime":Q,"c":C,"delta":1,"seed":SEED,"left_compact_mask":128,"r":r,"u":u,"t":t,"theta_zero":z,"unit_vacuum_functional_terms":row.len(),"ordered_screen_coordinates":reads,"operator":"P0 on compact highest 128, no central projection","membership_claim":false})
                    );
                    return;
                }
            }
        }
    }
    panic!("No vacuum component at the reference point");
}
