// Forward variation on the unreduced symmetric cube, using simple raises on the output.
use std::collections::BTreeMap as M;
type W = [u8; 5];
type Source = ([u8; 3], u32);
fn sign(x: u32) -> i128 {
    1 - 2 * (x.count_ones() as i128 % 2)
}
fn permute((k, m): Source, j: u8) -> (Source, i128) {
    let mut s = 1;
    let mut swap = |x: u8| {
        let p = x >> j & 3;
        if p == 3 {
            s = -s
        }
        if x & 1 != 0 {
            s = -s
        }
        if p == 1 || p == 2 {
            x ^ (3 << j)
        } else {
            x
        }
    };
    let mut t = k.map(&mut swap);
    t.sort();
    let mut n = 0u32;
    let mut d = 1;
    for i in 0..32 {
        if m >> i & 1 == 1 {
            let y = swap(i);
            d *= sign(n >> y);
            n |= 1 << y
        }
    }
    ((t, n), d * s)
}
fn letter(m: u32, i: u8, d: bool) -> Option<(u32, i128)> {
    let (j, f) = if d {
        if i & 1 != 0 {
            return None;
        }
        (30 - i, -sign((i & 21) as u32))
    } else {
        (i, 1)
    };
    let b = 1u32 << j;
    if (m & b == 0) != d {
        return None;
    }
    Some((m ^ b, f * sign(m & (b - 1))))
}
fn apply(
    mut k: W,
    word: &[u8],
    rows: &M<W, [i128; 2]>,
    cache: &mut M<(W, Vec<u8>), [i128; 2]>,
) -> [i128; 2] {
    k[1..].sort();
    if word.is_empty() {
        return rows.get(&k).copied().unwrap_or_default();
    }
    let key = (k, word.to_vec());
    if let Some(&v) = cache.get(&key) {
        return v;
    }
    let (&r, rest) = word.split_last().unwrap();
    let j = r - b'0';
    assert!(j < 4);
    let mut out = [0; 2];
    for l in 0..5 {
        if k[l] >> j & 3 == 2 {
            let mut q = k;
            q[l] ^= 3 << j;
            let x = apply(q, rest, rows, cache);
            for i in 0..2 {
                out[i] += x[i]
            }
        }
    }
    cache.insert(key, out);
    out
}
fn main() {
    let mut v = M::new();
    for l in include_str!("mixedpair.tsv").lines() {
        let a = l.split_whitespace().collect::<Vec<_>>();
        let m = u32::from_str_radix(a[4], 16).unwrap();
        let k = std::array::from_fn(|i| a[i + 1].parse::<u8>().unwrap());
        let x = a[0].parse::<i128>().unwrap();
        assert_ne!(x, 0);
        assert!(v.insert((k, m), x).is_none());
    }
    assert_eq!(v.len(), 1295);
    for (&k, &x) in &v {
        for j in 1..4 {
            let (t, g) = permute(k, j);
            assert_eq!(v[&t], -x * g);
        }
    }
    let mut rows = M::new();
    for (a, data) in [
        include_str!("row10240_0.tsv"),
        include_str!("row10240_1.tsv"),
    ]
    .iter()
    .enumerate()
    {
        for line in data.lines() {
            let t = line
                .split_whitespace()
                .map(|x| x.parse::<i128>().unwrap())
                .collect::<Vec<_>>();
            let k: W = std::array::from_fn(|i| t[i] as u8);
            rows.entry(k).or_insert([0i128; 2])[a] = t[5];
        }
    }
    let mut dual = M::new();
    for l in include_str!("dual10240.tsv").lines() {
        let a = l.split_whitespace().collect::<Vec<_>>();
        if a[0] != "0" {
            continue;
        }
        let m = u32::from_str_radix(a[2], 16).unwrap();
        dual.entry(m)
            .or_insert(vec![])
            .push((&a[1].as_bytes()[1..], a[3].parse::<i128>().unwrap()));
    }
    let mut acc = [[0i128; 2]; 2];
    let mut cache = M::new();
    for (&([a, b, c], m), &z) in &v {
        if m.count_ones() != 18 {
            continue;
        }
        for j in 0..32 {
            for left in [true, false] {
                let Some((n, s)) = letter(m, j, !left) else {
                    continue;
                };
                for i in 0..32 {
                    let Some((p, w)) = letter(n, i, left) else {
                        continue;
                    };
                    let Some(d) = dual.get(&p) else { continue };
                    for &(word, f) in d {
                        let y = apply([i, j, a, b, c], word, &rows, &mut cache);
                        for h in 0..2 {
                            acc[left as usize][h] += f * y[h] * w * s * z;
                        }
                    }
                }
            }
        }
    }
    let res: [i128; 2] = std::array::from_fn(|i| acc[0][i] + acc[1][i]);
    println!("signed orbit verified for {} terms; functional 0, right then left variation {acc:?}, sum {res:?}",v.len());
    assert_eq!(res, [22704, 0]);
    assert_ne!(acc[0][0], 0);
    assert_ne!(acc[1][0], 0);
}
