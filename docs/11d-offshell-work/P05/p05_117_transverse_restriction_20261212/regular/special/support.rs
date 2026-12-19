// Constant-coefficient character bound. No physical evaluation or rank replay.
use std::collections::BTreeSet;
use std::{
    env, fs,
    io::{self, Read},
};
type W = [i64; 4];
fn dom(mut a: W) -> W {
    a = a.map(i64::abs);
    a.sort_by(|x, y| y.cmp(x));
    a
}
fn dominates(a: W, b: W) -> bool {
    let mut d = 0;
    for j in 0..4 {
        d += a[j] - b[j];
        if d < 0 {
            return false;
        }
    }
    d % 2 == 0
}
fn dim(a: W) -> i128 {
    let r = [7, 5, 3, 1];
    let product = |x: W| {
        let y = x.map(i128::from);
        let mut z = y.iter().product::<i128>();
        for i in 0..4 {
            for j in i + 1..4 {
                z *= y[i] * y[i] - y[j] * y[j];
            }
        }
        z
    };
    let n = product(std::array::from_fn(|i| a[i] + r[i]));
    let d = product(r);
    assert_eq!(n % d, 0);
    n / d
}
fn main() {
    let bytes = fs::read(env::args().nth(1).unwrap()).unwrap();
    let g = |a: usize, i: usize, j: usize| {
        let k = 72 + 2 * (1024 * a + 32 * i + j);
        i16::from_le_bytes([bytes[k], bytes[k + 1]]) as i64
    };
    let mut weights = [[0; 4]; 16];
    for i in 0..4 {
        let (a, b) = (i + 2, i + 7);
        for x in 0..16 {
            for y in 0..32 {
                let val = (0..32)
                    .map(|z| g(a, y, z) * g(b, z, x) - g(b, y, z) * g(a, z, x))
                    .sum::<i64>();
                if x == y {
                    assert_ne!(val, 0);
                    weights[x][i] = val.signum()
                } else {
                    assert_eq!(val, 0)
                }
            }
        }
    }
    assert_eq!(weights.into_iter().collect::<BTreeSet<_>>().len(), 16);
    println!("doubled spin weights {weights:?}");
    let mut raw = String::new();
    io::stdin().read_to_string(&mut raw).unwrap();
    let (_, e) = raw.split_once("\"entries\":[[0,0,7,[").unwrap();
    let (word, nd) = e.split_once("],").unwrap();
    let (frac, _) = nd.split_once(']').unwrap();
    let (n, d) = frac.split_once(',').unwrap();
    assert!(
        n.trim_start_matches('-')
            .chars()
            .all(|c| c.is_ascii_digit())
            && n.bytes().any(|b| matches!(b, b'1'..=b'9'))
    );
    assert!(d.parse::<i128>().unwrap() > 0);
    let mut mask = 0u16;
    for j in word.split(',') {
        let i = j.parse::<u32>().unwrap();
        assert_eq!(mask >> i, 0);
        mask |= 1 << i
    }
    assert_eq!(mask.count_ones(), 11);
    let free = !mask;
    println!("input right 7, dual mask {mask}, nonzero {n}/{d}, missing {free:#06x}");
    let weight = |m: u16| {
        dom(std::array::from_fn(|j| {
            (0..16)
                .filter(|&i| m & (1 << i) != 0)
                .map(|i| weights[i][j])
                .sum()
        }))
    };
    let mut total = 0;
    for k in 0..=5 {
        let mut all = BTreeSet::new();
        let mut found = BTreeSet::new();
        for m in 0..=u16::MAX {
            if m.count_ones() == k {
                let a = weight(m);
                all.insert(a);
                if m & mask == 0 {
                    found.insert(a);
                }
            }
        }
        let mut lo = 0;
        for &a in &found {
            if all.iter().all(|&b| b == a || !dominates(b, a)) {
                println!("degree {k} forced {a:?} dimension {}", dim(a));
                lo += dim(a);
            }
        }
        total += lo;
    }
    println!(
        "corner bound {total}, restored {}, generic copies >= {}",
        256 * total,
        (total + 255) / 256
    );
}
