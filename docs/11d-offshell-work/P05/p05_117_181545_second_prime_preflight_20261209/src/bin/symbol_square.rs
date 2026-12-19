use serde_json::json;
use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufRead, BufReader},
};
const Q: i128 = 4293001441;
const P: i128 = 65521;
const C: i128 = 1808748429;
const H: [i128; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
fn sg(c: u32) -> i128 {
    1 - 2 * (c & 1) as i128
}
fn entry(word: usize, w0: usize) -> Option<(usize, i128)> {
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
            (1, 1) => s *= h * (1 - 2 * occ as i128),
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
fn m(x: i128) -> i128 {
    x.rem_euclid(Q)
}
fn inv(a: i128) -> i128 {
    let (mut r, mut n, mut s, mut t) = (Q, m(a), 0, 1);
    while n != 0 {
        let q = r / n;
        (r, n, s, t) = (n, r - q * n, t, s - q * t);
    }
    assert_eq!(r, 1);
    m(s)
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 2);
    for (j, n) in [(1u32, 4), (3, 16), (5, 30), (7, 40)] {
        let mut data = BTreeMap::<(i8, u16, u8, i8), Vec<i128>>::new();
        let mut cols: Vec<String> = vec![];
        for l in BufReader::new(File::open(format!("{}/j{j}/transport.tsv", args[1])).unwrap())
            .lines()
            .skip(1)
        {
            let l = l.unwrap();
            let s: Vec<_> = l.split('\t').collect();
            if cols.last().is_none_or(|q| q != s[0]) {
                assert!(!cols.iter().any(|q| q == s[0]));
                cols.push(s[0].to_owned());
            }
            let k = (
                s[1].parse().unwrap(),
                s[2].parse().unwrap(),
                s[3].parse().unwrap(),
                s[4].parse().unwrap(),
            );
            let r = data.entry(k).or_insert_with(|| vec![0; n + 1]);
            assert_eq!(r[cols.len() - 1], 0);
            r[cols.len() - 1] = s[5].parse().unwrap();
        }
        assert_eq!(cols.len(), n);
        let factor = (0..(j - 1) / 2).fold(sg(j * (j - 1) / 2), |a, _| m(-a * inv(16)));
        for b in 0..=u16::MAX {
            if b.count_ones() != j {
                continue;
            }
            if let Some((w, x)) = entry(b.reverse_bits() as usize, 192) {
                let h = (0..16)
                    .filter(|&i| b >> i & 1 != 0)
                    .fold(1, |a, i| a * H[i]);
                for e in [-1, 1] {
                    data.entry((e, b, w as u8, -1))
                        .or_insert_with(|| vec![0; n + 1])[n] = m(factor * h * x);
                }
            }
        }
        let mut piv = BTreeMap::<usize, Vec<i128>>::new();
        for row in data.values() {
            let mut r = row.clone();
            for (&k, p) in &piv {
                let x = r[k];
                if x != 0 {
                    for l in k..=n {
                        r[l] = m(r[l] - x * p[l]);
                    }
                }
            }
            if let Some(k) = r[..n].iter().position(|v| v % P != 0) {
                let a = inv(r[k]);
                for x in &mut r {
                    *x = m(*x * a);
                }
                assert!(piv.insert(k, r).is_none());
            }
            if piv.len() == n {
                break;
            }
        }
        assert_eq!(piv.len(), n);
        let mut x = vec![0; n];
        for (&k, r) in piv.iter().rev() {
            x[k] = m(r[n] - (k + 1..n).map(|i| r[i] * x[i]).sum::<i128>());
        }
        let mut fail = 0;
        let mut base_fail = 0;
        let mut first = None;
        for (k, r) in &data {
            let z = m(r[..n].iter().zip(&x).map(|(a, b)| a * b).sum::<i128>() - r[n]);
            if z != 0 {
                fail += 1;
                first.get_or_insert(json!([k, z]));
            }
            if z % P != 0 {
                base_fail += 1;
            }
        }
        println!(
            "{}",
            json!({"grade":j,"rows":data.len(),"columns":cols,"unit_pivots":n,"coefficients_A1":x,"base_fail":base_fail,"lift_fail":fail,"first":first,"seed_opened":false})
        );
    }
}
