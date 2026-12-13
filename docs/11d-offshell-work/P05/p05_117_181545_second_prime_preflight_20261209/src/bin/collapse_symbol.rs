use serde_json::json;
use std::collections::BTreeMap;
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
    Some((w, s))
}
fn fold(w: u16) -> usize {
    usize::from(w as u8 ^ ((w >> 8) as u8).reverse_bits())
}
fn main() {
    let mut all = vec![vec![0i64; 256]; 256];
    for b in 0..=u16::MAX {
        if ![1, 3, 5, 7].contains(&b.count_ones()) {
            continue;
        }
        let Some((_, x)) = entry(b.reverse_bits() as usize, 192) else {
            continue;
        };
        let f = fold(b);
        let h = (0..16)
            .filter(|&i| b >> i & 1 != 0)
            .fold(1, |a, i| a * H[i]);
        for t in 0..256 {
            let pre = t ^ f;
            if let Some((out, y)) = entry(b as usize, pre) {
                assert_eq!(out, t);
                all[t][pre] += -4 * h * x * y;
            }
        }
    }
    let mut ht = BTreeMap::new();
    let mut rows = vec![];
    for (t, r) in all.iter().enumerate() {
        let a: Vec<_> = r
            .iter()
            .enumerate()
            .filter(|&(_, x)| *x != 0)
            .map(|(j, x)| [j as i64, *x])
            .collect();
        *ht.entry(a.len()).or_insert(0) += 1;
        if !a.is_empty() {
            rows.push(json!([t, a]));
        }
    }
    println!(
        "{}",
        json!({"exact_integer_rails_coalesced":true,"nonzero_pre_counts":ht,"rows":rows,"seed_opened":false})
    );
}
