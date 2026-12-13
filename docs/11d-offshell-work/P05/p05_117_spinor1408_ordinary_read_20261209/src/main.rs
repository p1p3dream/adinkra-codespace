use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs};
const N: usize = 352;
const P: i64 = 65521;
fn read(p: &str, h: &str) -> Vec<u8> {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    b
}
fn m(x: i64) -> i64 {
    x.rem_euclid(P)
}
fn inv(mut a: i64) -> i64 {
    let (mut n, mut z) = (P - 2, 1);
    while n > 0 {
        if n % 2 == 1 {
            z = m(z * a)
        }
        a = m(a * a);
        n >>= 1;
    }
    z
}
fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}
fn main() {
    let arg: Vec<_> = env::args().collect();
    assert_eq!(arg.len(), 3, "ORDINARY_ARCHIVE SMITH_RECEIPT");
    let ba = read(
        &arg[1],
        "478137027af1a25e2582b7519317a6786700c3f84e45b12c4f3385320bd14b3e",
    );
    let sr: Value = serde_json::from_slice(&read(
        &arg[2],
        "6990913c619d00d0b0c74f7f1c7442bb6a38910addbab9055c39d681253770c0",
    ))
    .unwrap();
    assert_eq!(&ba[..8], b"EQSUSYP1");
    let e = |p: usize, i: usize, j: usize| {
        let k = 7104824 + 2 * (p * N * N + i * N + j);
        i16::from_le_bytes(ba[k..k + 2].try_into().unwrap()) as i64
    };
    let z = |i, j| e(0, i, j) - e(1, i, j);
    let a = |i, j| e(0, i, j) + e(1, i, j);
    let js: Vec<_> = sr["sectors"][2]["unit_principal_columns_in_spatial_order"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| 32 + x.as_u64().unwrap() as usize)
        .collect();
    assert_eq!(js.len(), 192);
    let f = (32..N).find(|c| !js.contains(c)).unwrap();
    let mut c: Vec<Vec<_>> = js
        .iter()
        .map(|&i| {
            js.iter()
                .map(|&j| m(z(i, j)))
                .chain([m(-z(i, f))])
                .collect()
        })
        .collect();
    let d = c.len();
    for k in 0..d {
        let i = (k..d).find(|&i| c[i][k] != 0).unwrap();
        c.swap(i, k);
        let z = inv(c[k][k]);
        for j in k..=d {
            c[k][j] = m(c[k][j] * z);
        }
        for i in 0..d {
            if i != k {
                let x = c[i][k];
                for j in k..=d {
                    c[i][j] = m(c[i][j] - x * c[k][j]);
                }
            }
        }
    }
    // The modular solve proposes a small fraction at the selected coordinate;
    // exact all-row validation, not reconstruction by assumption, certifies it.
    let v: Vec<_> = c
        .iter()
        .map(|r| {
            (1..=64)
                .find_map(|d| {
                    let u = m(d * r[192] + P / 2) - P / 2;
                    (u.abs() <= 64).then_some((u, d))
                })
                .unwrap()
        })
        .collect();
    let l = v.iter().fold(1, |a, &(_, b)| a / gcd(a, b) * b);
    let mut n = vec![0i64; N];
    n[f] = l;
    for (&j, (x, y)) in js.iter().zip(v) {
        n[j] = x * (l / y);
    }
    let h = n.iter().fold(0, |a, &b| gcd(a, b));
    for x in &mut n {
        *x /= h;
    }
    assert!(n[..32].iter().all(|&x| x == 0));
    let eq: Vec<_> = (0..N)
        .map(|i| {
            assert_eq!((0..N).map(|j| z(i, j) * n[j]).sum::<i64>(), 0);
            assert_eq!((0..N).map(|j| n[j] * z(j, i)).sum::<i64>(), 0);
            (0..N).map(|j| a(i, j) * n[j]).sum::<i64>()
        })
        .collect();
    for s in 0..32 {
        assert_eq!(eq[s], eq[32 + s]);
    } // Noether G(k)^T on the full equation vector.
    let pairing = n.iter().zip(&eq).map(|(x, y)| x * y).sum::<i64>();
    assert_ne!(pairing, 0);
    let sparse = |x: Vec<i64>| {
        x.into_iter()
            .enumerate()
            .filter(|&(_, v)| v != 0)
            .collect::<Vec<_>>()
    };
    println!(
        "{}",
        json!({"scope":"ordinary Rarita-Schwinger null equation class; separate direction from charge-transported A234 unless explicitly compared","dimension":128,"coordinates":"full 352 vector-major","field_cycle_and_left_detector_numerator":sparse(n),"equation_representative":sparse(eq),"detector_denominator":pairing,"normalization":"equation representative is (KF[0]+KF[1]) times field cycle, twice the raw KF first normal; detector annihilates the normalized Euler image as well","physical_reads":0})
    );
}
