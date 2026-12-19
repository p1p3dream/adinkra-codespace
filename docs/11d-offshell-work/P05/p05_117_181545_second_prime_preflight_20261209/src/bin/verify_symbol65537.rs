use serde_json::{Value, json};
use std::{collections::BTreeMap, fs};
const Q: i64 = 65537;
const C: i64 = 256;
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
fn sg(c: u32) -> i64 {
    1 - 2 * (c & 1) as i64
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
fn pow(a: i64, n: i64) -> i64 {
    let (mut a, mut n, mut b) = (m(a), n, 1);
    while n > 0 {
        if n & 1 != 0 {
            b = m(a * b);
        }
        a = m(a * a);
        n >>= 1;
    }
    b
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 2);
    let v: Value = serde_json::from_slice(&fs::read(&a[1]).unwrap()).unwrap();
    let mut amp = None;
    let mut out = vec![];
    for g in v["grade_compressions"].as_array().unwrap() {
        let j = g["grade"].as_u64().unwrap() as u32;
        assert_eq!(g["all_dminus1_w192xor_fold"], true);
        assert_eq!(g["paired_equal"], true);
        let r: Vec<[i64; 3]> =
            serde_json::from_value(g["plus_entries_mask_w_value"].clone()).unwrap();
        let z: BTreeMap<_, _> = r
            .iter()
            .map(|&[b, w, x]| (b as u16, (w as usize, x)))
            .collect();
        let mut hits = 0;
        for w in 0..=65535u16 {
            if w.count_ones() != j {
                continue;
            }
            match entry(w.reverse_bits() as usize, 192) {
                None => assert!(!z.contains_key(&w)),
                Some((q, x)) => {
                    let h = (0..16)
                        .filter(|&i| w >> i & 1 != 0)
                        .fold(1, |a, i| a * H[i]);
                    let expected = m(pow(-pow(16, Q - 2), ((j - 1) / 2) as i64)
                        * sg(j * (j - 1) / 2)
                        * h
                        * x);
                    let &(got_key, got) = z.get(&w).unwrap();
                    assert_eq!(got_key, q);
                    let s = *amp.get_or_insert(m(got * pow(expected, Q - 2)));
                    assert_eq!(got, m(s * expected));
                    hits += 1;
                }
            }
        }
        assert_eq!(hits, z.len());
        out.push(json!({"j":j,"paired_entries":2*hits}));
    }
    println!(
        "{}",
        json!({"prime":Q,"c":C,"amplitude":amp,"all_masks_exact_residue":true,"degrees":out,"physical_reads":0})
    );
}
fn m(x: i64) -> i64 {
    x.rem_euclid(Q)
}
