// Extend the sealed four-column witness by precisely the two eight projections.
use std::{collections::BTreeMap, fs};
type Key = (u32, u32, u32);
const A: [i64; 22] = [
    8, 0, 0, 0, -1, 3, 0, 4, 0, 6, -1, -2, 6, 0, 0, 1, -2, 6, 0, 0, 0, 8,
];
const B: [i64; 22] = [
    0, -1, 2, 6, 0, 0, 3, 0, 4, 0, 0, 0, 0, -1, 6, 0, 0, 0, -1, -1, 6, 0,
];
const P: [i64; 22] = [
    0, 0, 0, 0, 1, 1, 0, 0, 0, 2, 1, 2, 2, 0, 0, -1, 2, 2, 0, 0, 0, 0,
];
const Q: [i64; 22] = [
    0, 1, -2, 2, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 1, 1, 2, 0,
];
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let b = fs::read(&args[1]).unwrap();
    let i32at = |k| i32::from_le_bytes(b[k..k + 4].try_into().unwrap()) as i64;
    assert_eq!(i32at(0), 22);
    let mut mat = vec![[0; 4]; 256 * 256];
    let mut off = 4;
    for i in 0..22 {
        let n = i32at(off);
        off += 4;
        for _ in 0..n {
            let m = 256 * b[off] as usize + b[off + 1] as usize;
            for (j, c) in [A, B, P, Q].iter().enumerate() {
                mat[m][j] += i32at(off + 2) * c[i];
            }
            off += 6;
        }
    }
    assert_eq!(off, b.len());
    for (m, v) in mat.iter().enumerate() {
        let (x, y) = (m / 256, m % 256);
        for h in 0..2 {
            let belongs = |l: usize| l.count_ones() % 2 == 0 && (l & 225).count_ones() % 2 == h;
            if !belongs(x) || !belongs(y) {
                assert_eq!((v[h as usize], v[h as usize + 2]), (0, 0));
            }
            assert_eq!(
                v[h as usize] + v[h as usize + 2],
                8 * i64::from(x == y && belongs(x))
            );
        }
    }
    println!("two complementary eight operators verified at all 65536 mask pairs, scale 8");
    for (arg, p, old) in [(2, 65521i64, 33661), (3, 65537, 40621)] {
        let mut rows = BTreeMap::<Key, [i64; 6]>::new();
        for line in fs::read_to_string(&args[arg]).unwrap().lines() {
            let (k, v) = line.split_once('[').unwrap();
            let key: Vec<u32> = k.split_whitespace().map(|x| x.parse().unwrap()).collect();
            if key[0] + 16 - key[2].count_ones() != 3 {
                continue;
            }
            let r: Vec<i64> = v
                .strip_suffix(']')
                .unwrap()
                .split(", ")
                .map(|x| x.parse().unwrap())
                .collect();
            assert_eq!(r.len(), 49);
            let dot = |c: [i64; 22], off: usize| {
                (0..22)
                    .map(|i| r[i + off] * c[i])
                    .sum::<i64>()
                    .rem_euclid(p)
            };
            let w = [
                dot(A, 0),
                dot(B, 0),
                dot(A, 27),
                dot(B, 27),
                dot(P, 0),
                dot(Q, 0),
            ];
            assert_eq!((w[0] + w[1] + w[4] + w[5]) % p, 0);
            assert!(rows.insert((key[0], key[1], key[2]), w).is_none());
        }
        assert_eq!(rows.len(), 21);
        let base = [65311, 65390, 65438, 65453].map(|m| rows[&(0, 31, m)]);
        let mut piv = base;
        for k in 0..4 {
            let j = (k..4).find(|&j| piv[j][k] != 0).unwrap();
            piv.swap(k, j);
            let a = (1..p).find(|&v| v * piv[k][k] % p == 1).unwrap();
            for h in &mut piv[k] {
                *h = *h * a % p;
            }
            for j in 0..4 {
                if j != k {
                    let z = piv[j][k];
                    for i in 0..6 {
                        piv[j][i] = (piv[j][i] - z * piv[k][i]).rem_euclid(p);
                    }
                }
            }
        }
        let mut found = false;
        for (k, w) in &rows {
            let residual =
                |l: usize| (w[l] - (0..4).map(|i| w[i] * piv[i][l]).sum::<i64>()).rem_euclid(p);
            let (r, s) = (residual(4), residual(5));
            assert_eq!((r + s) % p, 0);
            if r != 0 {
                found = true;
                assert_eq!(*k, (0, 47, 65327));
                println!(
                    "p={p} extra row {k:?} {w:?} residues {r} {s} dets {} {}",
                    old * r % p,
                    old * s % p
                );
                break;
            }
        }
        assert!(found);
    }
}
