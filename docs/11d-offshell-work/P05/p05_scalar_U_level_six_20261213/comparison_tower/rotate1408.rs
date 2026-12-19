// Rotation test at doubled first two coordinates (18,4).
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
fn raw(t: i32, beta: i32) -> Vec<Word> {
    let mut out = vec![];
    for a in (3..32).step_by(4) {
        for b in (a..32).step_by(4) {
            for d in (b..32).step_by(4) {
                let k = [a, b, d];
                for i in 0..32 {
                    if i % 4 != 1 && i % 4 != 2 {
                        continue;
                    }
                    let m = 0xaaaaaaaau32 ^ (1 << i);
                    if wt(&k, m) == [18, 4, 2, beta, t] {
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
fn compute(beta: i32) -> Vec<Vec<[i128; 2]>> {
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
    let p = vec![w, b, d, e];
    let mut targets = Map::new();
    for (h, f) in p.iter().enumerate() {
        let k = f[0].keys().next().unwrap();
        for i in 0..32 {
            if i % 4 != 1 && i % 4 != 2 {
                continue;
            }
            let m = 0xaaaaaaaau32 ^ (1 << i);
            let t = wt(k, m);
            if t[..4] == [18, 4, 2, beta] && matches!(t[4], 0 | 2) {
                targets.insert((h, m), (t[4] != 2) as usize);
            }
        }
    }
    let mut t = targets.keys().copied().collect::<Vec<_>>();
    t.sort_by_key(|k| targets[k]);
    println!("target {t:?}");
    let a = raw(2, beta);
    let b = raw(0, beta)
        .into_iter()
        .filter(|x| x.1.count_ones() == 17)
        .collect::<Vec<_>>();
    println!(
        "v={} u17={} extras in v {}",
        a.len(),
        b.len(),
        a.iter().filter(|x| x.1.count_ones() == 17).count()
    );
    let mut rows = vec![vec![[0; 2]; a.len() + b.len()]; t.len()];
    for (j, &s) in a.iter().chain(b.iter()).enumerate() {
        let mut v = vec![(s, 1)];
        if j < a.len() && s.1.count_ones() == 15 {
            v.extend(down(s));
        }
        for ((k, m), sign) in v {
            for l in 0..32 {
                for i in 0..32 {
                    let mut key = [i, l, k[0], k[1], k[2]];
                    key[1..].sort();
                    for (h, q) in p.iter().enumerate() {
                        if q.iter().all(|f| !f.contains_key(&key)) {
                            continue;
                        }
                        for (y, d) in c(m, l) {
                            for (z, e) in c(y, i) {
                                let r = t.iter().position(|&x| x == (h, z)).unwrap();
                                for d0 in 0..2 {
                                    rows[r][j][d0] +=
                                        sign * d * e * q[d0].get(&key).copied().unwrap_or(0);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    rows
}
fn det(r: &[Vec<[i128; 2]>], cols: &[usize]) -> Vec<i128> {
    if cols.len() == 0 {
        return vec![1];
    }
    let mut ans = vec![0; 1 + cols.len()];
    for (i, &j) in cols.iter().enumerate() {
        let [a, b] = r[0][j];
        if (a, b) == (0, 0) {
            continue;
        }
        let mut s = cols.to_vec();
        s.remove(i);
        for (t, v) in det(&r[1..], &s).into_iter().enumerate() {
            let f = if i % 2 == 0 { v } else { -v };
            ans[t] += a * f;
            ans[t + 1] += b * f;
        }
    }
    ans
}
fn main() {
    let r = compute(2);
    assert_eq!((r.len(), r[0].len()), (6, 50));
    for a in 30..50 {
        for b in a + 1..50 {
            for c in b + 1..50 {
                for d in c + 1..50 {
                    assert_eq!(det(&r[2..], &[a, b, c, d]), vec![0; 5]);
                }
            }
        }
    }
    println!("4845 maximal minors of the correction block vanish coefficientwise");
    let d = det(&r, &[0, 1, 2, 3, 30, 31]);
    let g = d.iter().copied().fold(0, gcd);
    println!(
        "signed determinant content {g}, primitive coefficients {:?}",
        d.iter().map(|x| x / g).collect::<Vec<_>>()
    );
    let mut p = vec![1i128];
    for (a, b) in [(1, 0), (1, 0), (63, -1), (63, -1), (63, -1), (301, -3)] {
        p.push(0);
        for j in (0..p.len()).rev() {
            p[j] = p[j] * a + if j > 0 { b * p[j - 1] } else { 0 };
        }
    }
    assert_eq!(p, d.iter().map(|x| x / g).collect::<Vec<_>>());
    let s = compute(0);
    assert_eq!((s.len(), s[0].len()), (12, 68));
    for (x, y) in [(3, 301), (1, 63)] {
        let f = s
            .iter()
            .map(|row| {
                row.iter()
                    .enumerate()
                    .map(|(j, [a, b])| (j, x * a + y * b))
                    .filter(|&(_, z)| z != 0)
                    .collect::<Row>()
            })
            .collect::<Vec<_>>();
        let mut g = f.clone();
        for r in &mut g[4..] {
            r.retain(|&j, _| j >= 40);
        }
        let z = (rank(&g[..4]), rank(&g[4..]), rank(&f));
        println!("{x}:{y} base/extra/stack {z:?}");
        assert_eq!(z, if x == 3 { (3, 6, 10) } else { (2, 4, 6) });
    }
}
