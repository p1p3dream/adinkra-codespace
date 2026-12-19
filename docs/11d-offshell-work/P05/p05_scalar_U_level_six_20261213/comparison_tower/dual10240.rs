// A signed transpose check. No solve, sampling, or dependence on orbit-basis pivots.
use std::collections::BTreeMap as M;
type Raw = ([u8; 3], u32);
type R = M<Raw, i128>;
type T = [u8; 5];
fn put(b: &mut R, x: Raw, y: i128) {
    *b.entry(x).or_default() += y;
    if b[&x] == 0 {
        b.remove(&x);
    }
}
fn s(m: u32) -> i128 {
    if m.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn pull(seed: &M<T, i128>, path: &str) -> M<T, i128> {
    let mut a = seed.clone();
    for j in path[1..].bytes().map(|z| z - b'0') {
        assert!(j < 4);
        let mut out = M::new();
        for (k, v) in a {
            for i in 0..5 {
                if (k[i] >> j) & 3 != 1 || i >= 2 && k[i] == k[i - 1] {
                    continue;
                }
                let mut t = k;
                t[i] ^= 3 << j;
                let u = if i == 0 {
                    1
                } else {
                    t[1..].iter().filter(|&&b| b == t[i]).count() as i128
                };
                t[1..].sort();
                *out.entry(t).or_default() += v * u;
            }
        }
        out.retain(|_, a| *a != 0);
        a = out;
    }
    a
}
// Transpose: contraction becomes insertion, a single variation becomes removal.
fn adj(m: u32, i: u8, variation: bool) -> Option<(u32, i128)> {
    let mut f = 1;
    let mut j = i;
    if variation {
        if i & 1 != 0 {
            return None;
        }
        j = 30 - i;
        let n = i.count_ones();
        if n * (n + 1) / 2 % 2 == 0 {
            f = -f
        }
        for r in 0..5 {
            if i >> r & 1 == 1 {
                f *= s(((31 - i) & ((1 << r) - 1)) as u32)
            }
        }
    }
    let b = 1 << j;
    if (m & b != 0) != variation {
        return None;
    }
    Some((m ^ b, f * s(m & (b - 1))))
}
fn perm(l: u8, p: &[u8; 5], odd: bool) -> (u8, i128) {
    let mut d = if odd && l & 1 != 0 { -1 } else { 1 };
    let mut a = 0u8;
    for i in 0..5 {
        if l >> i & 1 != 0 {
            d *= s((a as u32) >> (p[i] + 1));
            a |= 1 << p[i]
        }
    }
    (a, d)
}
fn trans((k, m): Raw, p: &[u8; 5]) -> (Raw, i128) {
    let odd = perm(31, p, false).1 == -1;
    let mut d = 1;
    let mut a = k.map(|l| {
        let (b, c) = perm(l, p, odd);
        d *= c;
        b
    });
    a.sort();
    let mut y = 0u32;
    for i in 0..32 {
        if m >> i & 1 == 1 {
            let (j, c) = perm(i, p, odd);
            d *= c * s(y >> j);
            y |= 1 << j;
        }
    }
    ((a, y), d)
}
fn main() {
    let mut v = R::new();
    for l in include_str!("joint10240.tsv").lines() {
        let r = l.split_whitespace().collect::<Vec<_>>();
        let m = u32::from_str_radix(r[4], 16).unwrap();
        if m.count_ones() == 18 {
            put(
                &mut v,
                (std::array::from_fn(|j| r[j + 1].parse().unwrap()), m),
                r[0].parse().unwrap(),
            );
        }
    }
    assert_eq!(v.len(), 1112);
    let mut perms = vec![];
    for a in 1..5 {
        for b in 1..5 {
            for c in 1..5 {
                for d in 1..5 {
                    if a != b && a != c && a != d && b != c && b != d && c != d {
                        perms.push([0, a, b, c, d]);
                    }
                }
            }
        }
    }
    assert_eq!(perms.len(), 24);
    for p in &perms {
        for (&k, &x) in &v {
            let (l, g) = trans(k, p);
            assert_eq!(v[&l], x * g * perm(31, p, false).1);
        }
    }
    let mut response = [[0i128; 2]; 2];
    for anchor in 0..2 {
        let mut seed = M::<T, i128>::new();
        for line in std::fs::read_to_string(format!("row10240_{anchor}.tsv"))
            .unwrap()
            .lines()
        {
            let a = line
                .split_whitespace()
                .map(|x| x.parse::<i128>().unwrap())
                .collect::<Vec<_>>();
            seed.insert(std::array::from_fn(|j| a[j] as u8), a[5]);
        }
        let mut words = M::new();
        for channel in 0..2 {
            let mut zero = R::new();
            let mut jet = R::new();
            let mut mutation = R::new();
            for l in include_str!("dual10240.tsv").lines() {
                let r = l.split_whitespace().collect::<Vec<_>>();
                if r[0].parse::<usize>().unwrap() != channel {
                    continue;
                }
                let mask = u32::from_str_radix(r[2], 16).unwrap();
                assert_eq!(mask.count_ones(), 18);
                let coeff = r[3].parse::<i128>().unwrap();
                let f = words.entry(r[1]).or_insert_with(|| pull(&seed, r[1]));
                for (&t, &scale) in f.iter() {
                    for j in 1..5 {
                        if j > 1 && t[j] == t[j - 1] {
                            continue;
                        }
                        let mut k = t[1..].to_vec();
                        k.remove(j - 1);
                        let k: [u8; 3] = k.try_into().unwrap();
                        for (x, y) in [(false, false), (false, true), (true, false)] {
                            let Some((m, a)) = adj(mask, t[0], x) else {
                                continue;
                            };
                            let Some((n, b)) = adj(m, t[j], y) else {
                                continue;
                            };
                            let u = coeff * scale * a * b;
                            if !x && !y {
                                put(&mut zero, (k, n), u);
                            } else {
                                put(&mut jet, (k, n), u);
                                if x {
                                    put(&mut mutation, (k, n), u);
                                }
                            }
                        }
                    }
                }
            }
            let mut sum = R::new();
            let mut changed = R::new();
            for (i, p) in perms.iter().enumerate() {
                for (&k, &z) in &zero {
                    let (l, g) = trans(k, p);
                    put(&mut sum, l, z * g);
                    if i != 0 {
                        put(&mut changed, l, z * g);
                    }
                }
            }
            assert!(sum.is_empty());
            let eval = |f: &R| {
                f.iter()
                    .map(|(k, z)| z * v.get(k).copied().unwrap_or(0))
                    .sum::<i128>()
            };
            let y = eval(&jet);
            response[channel][anchor] = y;
            println!("functional {channel} anchor {anchor}: {} raw coefficients before, 0 after; dropping identity leaves {}; derivative {y}, left variation alone {}",zero.len(),changed.len(),eval(&mutation));
            if anchor == channel {
                assert!(!changed.is_empty());
            }
        }
    }
    assert_eq!(response, [[926640, 0], [0, 2179457280]]);
    println!(
        "normalized response {response:?}, determinant {}",
        response[0][0] * response[1][1]
    );
}
