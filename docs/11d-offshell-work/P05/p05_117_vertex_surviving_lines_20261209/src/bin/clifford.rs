use serde_json::json;
use std::{collections::BTreeMap as M, env, fs};
const Q: i64 = 65521;
const C: i64 = 41224;
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
fn m(x: i64) -> i64 {
    x.rem_euclid(Q)
}
fn sg(n: u32) -> i64 {
    1 - 2 * i64::from(n % 2)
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
fn main() {
    let a: Vec<_> = env::args().collect();
    let mut records = vec![];
    let t: usize = a[2].parse().unwrap();
    for j in [1, 3, 5, 7] {
        let f = fs::read_to_string(format!("{}/181545-frozen-j{j}.tsv", a[1])).unwrap();
        let mut z = M::new();
        for l in f.lines() {
            let n: Vec<i64> = l.split_whitespace().map(|a| a.parse().unwrap()).collect();
            assert_eq!(n[3], -1);
            assert!(z
                .insert((n[0], n[1] as usize), (n[2] as usize, n[4]))
                .is_none());
        }
        let mut hist = M::new();
        let mut h2 = M::new();
        let mut missing = 0;
        let mut wrong = 0;
        for w in 0..65536usize {
            if w.count_ones() != j {
                continue;
            }
            let mt = (w as u16).reverse_bits() as usize;
            let opp = (w as u8) ^ ((w >> 8) as u8).reverse_bits();
            let pre = t ^ opp as usize;
            let c = z.get(&(1, w)).copied();
            assert_eq!(c, z.get(&(-1, w)).copied());
            let dual = entry(mt, t);
            let normal = entry(w, pre);
            if c.is_some() != dual.is_some() {
                missing += 1;
            }
            if c.is_some() != normal.is_some() {
                wrong += 1;
            }
            if let Some((n, q)) = c {
                assert_eq!(n, pre);
                let pair = (w & mt).count_ones() / 2;
                let (_, k) = normal.unwrap();
                *hist.entry(format!("pair{pair}:{}", m(q * k))).or_insert(0) += 1;
                let (u, v) = dual.unwrap();
                assert_eq!(u, n);
                let orient = if j * (j - 1) / 2 % 2 == 1 { -1 } else { 1 };
                let met: i64 = (0..16)
                    .filter(|i| w & (1 << i) != 0)
                    .map(|i| H[i])
                    .product();
                let mut den = m(v * orient * met);
                let mut b = 1;
                let mut e = Q - 2;
                while e > 0 {
                    if e % 2 != 0 {
                        b = m(b * den);
                    }
                    den = m(den * den);
                    e /= 2;
                }
                *h2.entry(format!("pair{pair}:{}", m(q * b))).or_insert(0) += 1;
            }
        }
        records.push(json!({"grade":j,"support_misses_dual":missing,"support_misses_primal":wrong,"primal_products":hist,"dual_ratios":h2}));
    }
    println!("{}", json!(records));
}
