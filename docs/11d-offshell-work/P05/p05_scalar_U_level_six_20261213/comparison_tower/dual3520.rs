// No sweep or rank tests. Generate the dual sum by exterior permutations of one row.
use std::collections::BTreeMap as M;
type W = ([u8; 3], u32);
fn sign(m: u32) -> i64 {
    1 - 2 * (m.count_ones() as i64 % 2)
}
fn rot(i: u8, p: [u8; 5]) -> (u8, i64) {
    let mut b = 0u8;
    let mut d = 1;
    for a in 0..5 {
        if i >> a & 1 == 1 {
            let j = p[a];
            d *= sign((b >> j) as u32);
            b |= 1 << j;
        }
    }
    (b, d)
}
fn theta(m: u32, p: [u8; 5]) -> (u32, i64) {
    let mut b = 0u32;
    let mut d = 1;
    for i in 0..32 {
        if m >> i & 1 == 1 {
            let (j, x) = rot(i, p);
            d *= x * sign(b >> j);
            b |= 1 << j;
        }
    }
    (b, d)
}
fn transpose(m: u32, i: u8, jet: bool) -> Option<(u32, i64)> {
    let mut j = i;
    let mut x = 1;
    if jet {
        if i & 1 != 0 {
            return None;
        }
        let n = i.count_ones();
        j = (31 ^ i) ^ 1;
        if n * (n + 1) / 2 % 2 == 0 {
            x = -1
        }
        for r in 0..5 {
            if i >> r & 1 == 1 {
                x *= sign(((31 ^ i) & ((1 << r) - 1)) as u32)
            }
        }
    }
    let b = 1 << j;
    if (m & b != 0) != jet {
        return None;
    }
    Some((m ^ b, x * sign(m & (b - 1))))
}
fn main() {
    let h = (0..32u32)
        .filter(|i| i.count_ones() >= 3)
        .fold(0u32, |a, i| a | 1 << i);
    let v = ([31; 3], h | 2);
    assert_eq!(v.1.count_ones(), 17);
    let mut zero = M::<W, i64>::new();
    let mut omitted = zero.clone();
    let mut response = [0; 2];
    let mut reads = vec![];
    for r in 0..4 {
        for s in r + 1..5 {
            let axes = (0..5u8).filter(|&x| x != r && x != s).collect::<Vec<_>>();
            let p = [axes[0], axes[1], axes[2], r, s];
            let (m, t) = theta(h | (1 << 24), p);
            let mut y = 0;
            for line in include_str!("function3520.tsv").lines() {
                let a = line
                    .split_whitespace()
                    .map(|x| x.parse::<i64>().unwrap())
                    .collect::<Vec<_>>();
                let mut scale = a[5] * t * rot(31, p).1;
                let mut word: [u8; 5] = std::array::from_fn(|i| {
                    let (l, f) = rot(a[i] as u8, p);
                    scale *= f;
                    l
                });
                word[1..].sort();
                for j in 1..5 {
                    if j > 1 && word[j] == word[j - 1] {
                        continue;
                    }
                    let mut k = word[1..].to_vec();
                    k.remove(j - 1);
                    let k: [u8; 3] = k.try_into().unwrap();
                    for (d, e) in [(false, false), (true, false), (false, true)] {
                        let Some((n, f)) = transpose(m, word[0], d) else {
                            continue;
                        };
                        let Some((b, g)) = transpose(n, word[j], e) else {
                            continue;
                        };
                        let val = scale * f * g;
                        if !d && !e {
                            assert_eq!(b.count_ones(), 19);
                            *zero.entry((k, b)).or_default() += val;
                            if (r, s) != (3, 4) {
                                *omitted.entry((k, b)).or_default() += val
                            }
                        } else if (k, b) == v {
                            response[d as usize] += val;
                            y += val;
                        }
                    }
                }
            }
            reads.push(y);
        }
    }
    zero.retain(|_, x| *x != 0);
    omitted.retain(|_, x| *x != 0);
    println!("literal seed {:08x} signed reads {reads:?}", v.1);
    println!(
        "pullback {} nonzero terms, omit identity {} terms; variations {response:?}",
        zero.len(),
        omitted.len()
    );
    assert!(zero.is_empty());
    assert!(!omitted.is_empty());
    assert_eq!(response.iter().sum::<i64>(), 2016);
}
