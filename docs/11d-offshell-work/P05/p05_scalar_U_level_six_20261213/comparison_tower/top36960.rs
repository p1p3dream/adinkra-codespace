// Grade 18 Clifford action on the 36960 pencil. Pair basis: empty slots are c_a vacua.
use std::collections::{BTreeMap as Map, BTreeSet, VecDeque};
type F = Map<[u8; 5], i128>;
type Row = Map<usize, i128>;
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
fn read(i: u8) -> F {
    let mut f = F::new();
    for l in std::fs::read_to_string(format!("row36960_{i}.tsv"))
        .unwrap()
        .lines()
    {
        let a = l
            .split_whitespace()
            .map(|x| x.parse::<i128>().unwrap())
            .collect::<Vec<_>>();
        f.insert(std::array::from_fn(|j| a[j] as u8), a[5]);
    }
    f
}
const A: [u8; 16] = [3, 5, 6, 9, 10, 12, 0, 1, 2, 4, 8, 16, 17, 18, 20, 24];
fn act(c: u8, m: usize) -> Option<(usize, i128)> {
    let i = A.iter().position(|&x| x == c || x == 31 - c).unwrap();
    let b = 1 << i;
    let annih = A[i] == c;
    if (m & b != 0) != annih {
        return None;
    }
    let mut v = if (m & (b - 1)).count_ones() % 2 == 0 {
        1
    } else {
        -1
    };
    if annih {
        v *= if (c & 10).count_ones() % 2 == 0 {
            -2
        } else {
            2
        };
    }
    Some((m ^ b, v))
}
fn action(f: &F) -> Map<usize, Row> {
    let mut out = Map::<usize, Row>::new();
    for (&k, &v) in f {
        for b in 1..5 {
            if b > 1 && k[b] == k[b - 1] {
                continue;
            }
            let z = (1..5).filter(|&i| i != b).map(|i| k[i]).collect::<Vec<_>>();
            if z.iter().any(|&x| x != 15 && x != 31) {
                continue;
            }
            let j = z.iter().filter(|&&x| x == 15).count();
            for m in 0..64 {
                if let Some((n, s)) = act(k[b], m) {
                    if let Some((l, t)) = act(k[0], n) {
                        put(out.entry(l).or_default(), j * 64 + m, v * s * t)
                    }
                }
            }
        }
    }
    out.retain(|_, r| !r.is_empty());
    out
}
fn main() {
    let mut q = VecDeque::from([([read(0), read(1)], 0usize, vec![])]);
    let mut b = Map::new();
    let mut cnt = [0; 2];
    let mut rows: [Vec<(usize, Row)>; 3] = std::array::from_fn(|_| Vec::new());
    let mut lines = BTreeSet::new();
    while let Some((f, d, word)) = q.pop_front() {
        if !pivot(&mut b, f[0].clone()) {
            continue;
        }
        cnt[d] += 1;
        for l in 0..5 {
            let nd = d + usize::from(l == 3);
            if nd < 2 {
                let mut w = word.clone();
                w.push(l);
                q.push_back(([lower(&f[0], l), lower(&f[1], l)], nd, w));
            }
        }
        let [a, c] = f.each_ref().map(action);
        for &k in a.keys().chain(c.keys()).collect::<BTreeSet<_>>() {
            let r = a.get(&k).cloned().unwrap_or_default();
            let t = c.get(&k).cloned().unwrap_or_default();
            let (v, w) = (*r.get(&0).unwrap_or(&0), *t.get(&0).unwrap_or(&0));
            if (v, w) != (0, 0) {
                let g = gcd(v, w) * if v < 0 || v == 0 && w < 0 { -1 } else { 1 };
                if lines.insert((v / g, w / g)) {
                    println!("word {word:?} d={d} k={k} v,w={v},{w}");
                }
            }
            let mut z = r.clone();
            for (&i, &x) in &t {
                put(&mut z, i, -2 * x);
            }
            if d == 0 {
                assert!(z.is_empty());
            }
            for (i, s) in [r, t, z].into_iter().enumerate() {
                if !s.is_empty() {
                    rows[i].push((d, s))
                }
            }
        }
    }
    println!("cnt {cnt:?}, lines {lines:?}");
    assert_eq!(cnt, [16, 102]);
    assert_eq!(lines, BTreeSet::from([(1, 0)]));
    for (i, m) in rows.iter().enumerate() {
        for h in 0..2 {
            let r = m
                .iter()
                .filter(|(d, _)| *d <= h)
                .map(|(_, s)| s.clone())
                .collect::<Vec<_>>();
            let mut b = Map::new();
            for x in &r {
                pivot(&mut b, x.clone());
            }
            assert_eq!(b.len(), [[254, 256], [254, 254], [0, 256]][i][h]);
            if i == 1 {
                assert!(r
                    .iter()
                    .all(|s| !s.contains_key(&0) && !s.contains_key(&255)));
            }
            println!(
                "i {i} through depth {h}: rank {} free {:?}",
                b.len(),
                (0..256)
                    .filter(|k| !b.contains_key(k))
                    .take(16)
                    .collect::<Vec<_>>()
            );
        }
    }
}
