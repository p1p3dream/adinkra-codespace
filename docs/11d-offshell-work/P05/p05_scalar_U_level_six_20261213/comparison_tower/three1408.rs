// 1408, exceptional line 1:63. Build from row stencils, three flips.
use std::collections::BTreeMap as Map;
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
fn rank(rows: &[Row]) -> usize {
    let mut b = Map::new();
    for r in rows.iter().rev() {
        pivot(&mut b, r.clone());
    }
    b.len()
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
type Word = ([u8; 3], u32);
fn sgn(m: u32) -> i128 {
    if m.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn c(m: u32, i: u8) -> Vec<(u32, i128)> {
    let mut ans = vec![];
    let lo = 1u32 << i;
    let hi = 1u32 << (31 - i);
    if m & lo != 0 {
        ans.push((m ^ lo, sgn(m & (lo - 1))))
    }
    if m & hi == 0 {
        ans.push((m ^ hi, -sgn((i & 10) as u32) * sgn(m & (hi - 1))))
    }
    ans
}
fn wt(a: &[u8], m: u32) -> [i32; 5] {
    std::array::from_fn(|i| {
        a.iter()
            .copied()
            .chain((0u8..32).filter(|&j| m >> j & 1 == 1))
            .map(|j| if j >> i & 1 == 0 { -1 } else { 1 })
            .sum()
    })
}
fn patterns() -> Vec<u32> {
    let mut a = vec![];
    for i in 0..32 {
        for j in 0..i {
            for k in 0..j {
                if matches!(k % 4, 1 | 2) && matches!(i % 4, 1 | 2) && matches!(j % 4, 1 | 2) {
                    a.push(0xaaaaaaaau32 ^ (1 << i) ^ (1 << j) ^ (1 << k));
                }
            }
        }
    }
    a
}
fn raw(t: i32, x: i32, y: i32) -> Vec<Word> {
    let mut out = vec![];
    for a in (3..32).step_by(4) {
        for b in (a..32).step_by(4) {
            for d in (b..32).step_by(4) {
                let k = [a, b, d];
                for m in patterns() {
                    if wt(&k, m) == [16, 6, x, y, t] {
                        out.push((k, m));
                    }
                }
            }
        }
    }
    out
}
fn down((k, m): Word) -> Vec<(Word, i128)> {
    let mut ans = vec![];
    for i in 0..3 {
        if k[i] >= 16 {
            let mut r = k;
            r[i] -= 16;
            r.sort();
            ans.push(((r, m), 1));
        }
    }
    for i in 0..16 {
        let l = 1 << i;
        let h = l << 16;
        if m & h != 0 && m & l == 0 {
            ans.push(((k, m ^ h ^ l), sgn(m & (h - 2 * l))));
        }
    }
    ans
}
fn compute(limit: u32, x: i32, y: i32, h: i32) -> (usize, usize, Vec<Vec<[i128; 2]>>) {
    let mut w: Vec<F> = vec![];
    for i in 0..2 {
        let mut r = F::new();
        for line in std::fs::read_to_string(format!("row1408_{i}.tsv"))
            .unwrap()
            .lines()
        {
            let a = line
                .split_whitespace()
                .map(|x| x.parse::<i128>().unwrap())
                .collect::<Vec<_>>();
            r.insert(std::array::from_fn(|j| a[j] as u8), a[5]);
        }
        w.push(r);
    }
    let f = |a: &Vec<F>, j: u8| a.iter().map(|r| lower(r, j)).collect::<Vec<F>>();
    let b = f(&w, 4);
    let d = f(&b, 3);
    let e = f(&d, 4);
    let f2 = f(&d, 2);
    let f3 = f(&f2, 4);
    let f4 = f(&f3, 3);
    let f5 = f(&f4, 4);
    let p = vec![w, b, d, e, f2, f3, f4, f5];
    let mut targets = Map::new();
    for (r0, f) in p.iter().enumerate() {
        let k = f[0].keys().next().unwrap();
        for m in patterns() {
            let t = wt(k, m);
            if t[..4] == [16, 6, x, y] && (t[4] == h || t[4] == h - 2) {
                targets.insert((r0, m), (t[4] != h) as usize);
            }
        }
    }
    let mut t = targets.keys().copied().collect::<Vec<_>>();
    t.sort_by_key(|k| targets[k]);
    println!("output rows {}", t.len());
    for (i, &(id, m)) in t.iter().enumerate() {
        if i >= 14 {
            println!("{} id {id} {m:08x}", i - 14)
        }
    }
    let a = raw(h, x, y)
        .into_iter()
        .filter(|x| x.1.count_ones() >= limit)
        .collect::<Vec<_>>();
    let b = raw(h - 2, x, y)
        .into_iter()
        .filter(|x| x.1.count_ones() > limit)
        .collect::<Vec<_>>();
    println!(
        "v={} u19={} extras in v {}",
        a.len(),
        b.len(),
        a.iter().filter(|x| x.1.count_ones() > limit).count()
    );
    println!("base {}", targets.values().filter(|&&x| x == 0).count());
    let mut rows = vec![vec![[0; 2]; a.len() + b.len()]; t.len()];
    let mut ops = Map::new();
    for (h, f) in p.iter().enumerate() {
        for idx in 0..2 {
            for (key, value) in &f[idx] {
                for r in 1..5 {
                    if r > 1 && key[r] == key[r - 1] {
                        continue;
                    }
                    let mut k = key[1..].to_vec();
                    k.remove(r - 1);
                    let triple: [u8; 3] = k.try_into().unwrap();
                    ops.entry(triple)
                        .or_insert_with(Vec::new)
                        .push((key[r], key[0], h, idx, *value));
                }
            }
        }
    }
    for (j, &s) in a.iter().chain(b.iter()).enumerate() {
        let mut v = vec![(s, 1)];
        if j < a.len() && s.1.count_ones() == limit {
            v.extend(down(s));
        }
        for ((k, m), sign) in v {
            for &(l, i, h, idx, value) in ops.get(&k).into_iter().flatten() {
                for (y, d) in c(m, l) {
                    for (z, e) in c(y, i) {
                        let r = t.iter().position(|&x| x == (h, z)).unwrap();
                        rows[r][j][idx] += sign * d * e * value;
                    }
                }
            }
        }
    }
    (a.len(), targets.values().filter(|&&x| x == 0).count(), rows)
}
fn relations(rows: &[Row], n: usize) -> Vec<Row> {
    let mut b = Map::<usize, Row>::new();
    let mut ans = vec![];
    for (j, r) in rows.iter().enumerate() {
        let mut v = r
            .iter()
            .map(|(&i, &x)| (i + rows.len(), x))
            .collect::<Row>();
        v.insert(j, 1);
        loop {
            let (&k, &a) = v.last_key_value().unwrap();
            if k < rows.len() {
                ans.push(v);
                break;
            }
            assert!(k < rows.len() + n);
            let Some(t) = b.get(&k) else {
                b.insert(k, v);
                break;
            };
            let d = t[&k];
            let c = gcd(a, d);
            for x in v.values_mut() {
                *x *= d / c
            }
            for (&i, &y) in t {
                put(&mut v, i, -a / c * y)
            }
            let g = v.values().copied().fold(0, gcd);
            for x in v.values_mut() {
                *x /= g
            }
        }
    }
    ans.sort_by_key(|x| (x.len(), x.values().map(|v| v.abs()).sum::<i128>()));
    ans
}
fn main() {
    let (num, n, rows) = compute(17, 4, 2, 2);
    assert_eq!((num, n), (181, 14));
    let f = rows
        .iter()
        .map(|r| {
            r.iter()
                .enumerate()
                .map(|(j, [a, b])| (j, a + 63 * b))
                .filter(|&(_, z)| z != 0)
                .collect::<Row>()
        })
        .collect::<Vec<_>>();
    let mut g = f.clone();
    for r in &mut g[n..] {
        r.retain(|&j, _| j >= num);
    }
    let ranks = (rank(&g[..n]), rank(&g[n..]), rank(&f));
    println!("ranks {ranks:?}");
    assert_eq!(ranks, (12, 8, 22));
    let cols = (0..num)
        .map(|j| {
            g[..n]
                .iter()
                .enumerate()
                .filter_map(|(i, r)| r.get(&j).map(|&x| (i, x)))
                .collect()
        })
        .collect::<Vec<Row>>();
    let aa = relations(&cols, n);
    let bb = relations(&g[n..], rows[0].len());
    let mut best = None;
    for v in &aa {
        for u in &bb {
            let s = v
                .iter()
                .map(|(&j, &z)| {
                    u.iter()
                        .map(|(&i, &y)| z * y * f[i + n].get(&j).copied().unwrap_or(0))
                        .sum::<i128>()
                })
                .sum::<i128>();
            if s != 0 {
                let cand = (v.len() + u.len(), v, u, s);
                if best.is_none_or(|a| cand < a) {
                    best = Some(cand);
                }
            }
        }
    }
    let (_, v, u, s) = best.unwrap();
    let a = raw(2, 4, 2)
        .into_iter()
        .filter(|x| x.1.count_ones() >= 17)
        .collect::<Vec<_>>();
    println!("v {v:?} left {u:?} value {s}");
    for (&i, k) in v {
        println!("{k} {:?} {:08x}", a[i].0, a[i].1);
    }
}
