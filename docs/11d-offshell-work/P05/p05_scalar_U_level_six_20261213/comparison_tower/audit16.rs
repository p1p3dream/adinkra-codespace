// Independent simple-root construction. Integer row rank; high bits first in theta.
use std::collections::{BTreeMap as Map, BTreeSet, VecDeque};
type F = Map<[u8; 5], i128>;
type Row = Map<usize, i128>;
type W = [i16; 4];
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn put<K: Ord + Copy>(r: &mut Map<K, i128>, k: K, x: i128) {
    *r.entry(k).or_default() += x;
    if r[&k] == 0 {
        r.remove(&k);
    }
}
fn pivot<K: Ord + Copy>(b: &mut Map<K, Map<K, i128>>, mut v: Map<K, i128>) -> bool {
    while let Some((&k, _)) = v.last_key_value() {
        let g = v.values().copied().fold(0, gcd);
        for x in v.values_mut() {
            *x /= g
        }
        if let Some(t) = b.get(&k) {
            let (a, d) = (v[&k], t[&k]);
            let c = gcd(a, d);
            for x in v.values_mut() {
                *x *= d / c
            }
            for (&j, &y) in t {
                put(&mut v, j, -a / c * y)
            }
        } else {
            b.insert(k, v);
            return true;
        }
    }
    false
}
fn rank(rows: &[Row]) -> usize {
    let mut b = Map::new();
    for r in rows.iter().rev() {
        pivot(&mut b, r.clone());
    }
    b.len()
}
fn weight(l: &[u8]) -> W {
    std::array::from_fn(|i| {
        l.iter()
            .map(|x| if x & (1 << i) == 0 { -1 } else { 1 })
            .sum()
    })
}
fn sub(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] - y[i])
}
fn lower(v: &F, j: u8) -> F {
    let mut out = F::new();
    for (&k, &a) in v {
        for i in 0..5 {
            if (k[i] >> j) & 3 != 1 || (i >= 2 && k[i] == k[i - 1]) {
                continue;
            }
            let mut l = k;
            l[i] ^= if j == 4 { 16 } else { 3 << j };
            let mult = if i == 0 {
                1
            } else {
                l[1..].iter().filter(|&&x| x == l[i]).count() as i128
            };
            l[1..].sort_unstable();
            put(&mut out, l, a * mult)
        }
    }
    out
}
fn build() -> Vec<F> {
    let mut phi = F::new();
    for line in std::fs::read_to_string("function3520.tsv").unwrap().lines() {
        let a = line
            .split_whitespace()
            .map(|x| x.parse::<i128>().unwrap())
            .collect::<Vec<_>>();
        phi.insert(std::array::from_fn(|i| a[i] as u8), a[5]);
    }
    assert_eq!(phi.len(), 415);
    let mut b = Map::new();
    let mut q = VecDeque::from([(phi, 0)]);
    let mut basis = vec![];
    let mut cnt = [0; 2];
    while let Some((v, d)) = q.pop_front() {
        if !pivot(&mut b, v.clone()) {
            continue;
        }
        cnt[d] += 1;
        for j in 0..5 {
            let nd = d + usize::from(j == 3);
            if nd < 2 {
                q.push_back((lower(&v, j), nd));
            }
        }
        basis.push(v);
    }
    println!("Levi grades 5 and 4: {cnt:?} dual coordinates");
    basis
}
fn sign(k: u32) -> i128 {
    if k % 2 == 0 {
        1
    } else {
        -1
    }
}
fn act(mask: u32, i: u8) -> Vec<(u32, i128, usize)> {
    let mut out = vec![];
    let other = 31 ^ i;
    let mut swaps = 0;
    for r in 0..5 {
        if i >> r & 1 != 0 {
            swaps += (other & ((1 << r) - 1)).count_ones()
        }
    }
    let d = i.count_ones();
    let c = -sign(swaps + d * (d + 1) / 2);
    for (k, u, p) in [
        (i, 1, 0),
        (other, c * sign(other.count_ones()), 1),
        (
            other ^ 16,
            c * sign((other & 15).count_ones()),
            if other < 16 { 2 } else { 3 },
        ),
    ] {
        if ((mask >> k) & 1 == 1) == (p == 0) {
            let inv = (mask as u64 >> (k + 1)).count_ones();
            out.push((mask ^ (1 << k), u * sign(inv), p));
        }
    }
    out
}
fn thetas() -> Map<W, Vec<u32>> {
    let mut m = Map::new();
    m.insert([0; 4], vec![0u32]);
    let mut high = 12;
    for i in 0..32u8 {
        let u = weight(&[i]);
        high -= u.iter().sum::<i16>().max(0) / 2;
        let mut t = Map::new();
        for (w, xs) in m {
            for x in xs {
                for use_it in [false, true] {
                    let a = if use_it {
                        std::array::from_fn(|j| w[j] + u[j])
                    } else {
                        w
                    };
                    if a.iter().sum::<i16>() / 2 + high >= 10 {
                        t.entry(a).or_insert_with(Vec::new).push(if use_it {
                            x | (1 << i)
                        } else {
                            x
                        })
                    }
                }
            }
        }
        m = t;
    }
    m
}
fn main() {
    let rows = build();
    let th = thetas();
    let w = [14, 8, 6, 4];
    let mut tgt = Map::new();
    let mut lookup = Map::new();
    for (idx, r) in rows.iter().enumerate() {
        let wt = weight(r.keys().next().unwrap());
        if let Some(ms) = th.get(&sub(w, wt)) {
            for &m in ms {
                tgt.insert((idx, m), tgt.len());
            }
        }
        for (&k, &a) in r {
            assert_eq!(weight(&k), wt);
            lookup.entry(k).or_insert_with(Vec::new).push((idx, a));
        }
    }
    let n = tgt.len();
    let mut parts = vec![vec![Row::new(); n]; 6];
    let mut count = 0;
    let mut cs = BTreeSet::new();
    for a in 0..32 {
        for b in a..32 {
            for c in b..32 {
                let triple = [a, b, c];
                let Some(ms) = th.get(&sub(w, weight(&triple))) else {
                    continue;
                };
                cs.insert(triple);
                for j in 0..32 {
                    for i in 0..32 {
                        let mut k = [i, j, a, b, c];
                        k[1..].sort_unstable();
                        let Some(out) = lookup.get(&k) else { continue };
                        for (col, &m) in ms.iter().enumerate() {
                            for (v, x, d) in act(m, j) {
                                for (z, y, e) in act(v, i) {
                                    for &(idx, u) in out {
                                        let h = tgt[&(idx, z)];
                                        let f = x * y * u;
                                        if d * e == 0 {
                                            put(&mut parts[d + e][h], count + col, f)
                                        }
                                        if d < 2 && e < 2 {
                                            put(&mut parts[4][h], count + col, f);
                                            if d * e == 0 {
                                                put(&mut parts[5][h], count + col, f)
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                count += ms.len();
            }
        }
    }
    println!(
        "raw cubics={} columns={count}, independent output coordinates={n}",
        cs.len()
    );
    let (z, p, bad) = (rank(&parts[0]), rank(&parts[4]), rank(&parts[5]));
    let mut jet = parts[0].clone();
    for i in 1..4 {
        for j in 0..n {
            let mut r = parts[i][j].clone();
            for (&k, &a) in &parts[0][j] {
                put(&mut r, k + i * count, a)
            }
            jet.push(r)
        }
    }
    let jr = rank(&jet);
    println!(
        "origin={z}, nonnull={p}, jet={jr}, lower={}, truncated parity rank={bad}",
        jr - 3 * z
    );
    assert_eq!([z, p, jr], [182, 184, 732]);
    assert_ne!(p, bad);
}
