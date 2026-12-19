use std::collections::BTreeMap as Map;
type F = Map<[u8; 5], i128>;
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
type W = [i8; 4];
fn sf(m: u8) -> i64 {
    if m.count_ones() % 2 == 1 {
        -1
    } else {
        1
    }
}
fn sw(m: u32) -> i64 {
    if m.count_ones() % 2 == 1 {
        -1
    } else {
        1
    }
}
fn mul(m: u32, i: u8) -> Vec<(u32, i64, usize)> {
    let mut out = vec![];
    let b = 1u32 << i;
    if m & b != 0 {
        out.push((m ^ b, sw(m & (b - 1)), 0));
    }
    let j = 31 - i;
    let f = -sf(i & 21);
    for (u, s, d) in [
        (j, f * sf(j), 1),
        (j ^ 16, f * sf(j & 15), if j & 16 == 0 { 2 } else { 3 }),
    ] {
        let t = 1u32 << u;
        if m & t == 0 {
            out.push((m | t, s * sw(m & (t - 1)), d))
        }
    }
    out
}
fn wt(v: &[u8], m: u32) -> W {
    let mut w = [0i8; 4];
    for i in v
        .iter()
        .copied()
        .chain((0..32).filter(|&i| m >> i & 1 == 1))
    {
        for j in 0..4 {
            w[j] += if i >> j & 1 == 1 { 1 } else { -1 }
        }
    }
    w
}
fn inputs() -> Vec<Map<[u8; 3], i128>> {
    let seed = Map::from([
        ([3, 31], 1i128),
        ([7, 27], -1),
        ([11, 23], 1),
        ([15, 19], -1),
    ]);
    let mut v = vec![];
    let mut seen = Map::new();
    let mut q = std::collections::VecDeque::from([seed]);
    while let Some(b) = q.pop_front() {
        if b.is_empty() || !pivot(&mut seen, b.clone()) {
            continue;
        }
        for x in 0..32 {
            let mut f = Map::new();
            for (&[a, c], &n) in &b {
                let mut t = [x, a, c];
                t.sort();
                f.insert(t, n);
            }
            {
                v.push(f);
            }
        }
        for j in 0..5 {
            let mut c = Map::new();
            for (&k, &n) in &b {
                for t in 0..2 {
                    if k[t] >> j & 3 != 1 {
                        continue;
                    }
                    let mut z = k;
                    z[t] ^= if j == 4 { 16 } else { 3 << j };
                    z.sort();
                    put(&mut c, z, n);
                }
            }
            q.push_back(c);
        }
    }
    assert_eq!(seen.len(), 55);
    v
}
fn basis() -> Vec<F> {
    let mut a = F::new();
    for l in std::fs::read_to_string("row4224_1.tsv").unwrap().lines() {
        let s = l
            .split_whitespace()
            .map(|x| x.parse::<i128>().unwrap())
            .collect::<Vec<_>>();
        a.insert(std::array::from_fn(|i| s[i] as u8), s[5]);
    }
    let mut q = std::collections::VecDeque::from([(a, Map::from([([31, 31, 31], 1i128)]))]);
    let mut b = Map::new();
    let mut v = vec![];
    while let Some((f, t)) = q.pop_front() {
        if !pivot(&mut b, t.clone()) {
            continue;
        }
        for j in 0..5 {
            let mut r = Map::new();
            for (&k, &n) in &t {
                for i in 0..3 {
                    if k[i] >> j & 3 != 1 || (i > 0 && k[i] == k[i - 1]) {
                        continue;
                    }
                    let mut z = k;
                    z[i] ^= if j == 4 { 16 } else { 3 << j };
                    let a = z.iter().filter(|&&l| l == z[i]).count() as i128;
                    z.sort();
                    put(&mut r, z, a * n);
                }
            }
            if !r.is_empty() {
                q.push_back((lower(&f, j), r));
            }
        }
        v.push(f);
    }
    assert_eq!(v.len(), 4224);
    v
}
fn main() {
    let ins = inputs();
    let mut ix = Map::new();
    for (i, k) in ins.iter().enumerate() {
        for (&s, &n) in k {
            ix.entry(s).or_insert(vec![]).push((i, n));
        }
    }
    let rows = basis();
    let mut bank = vec![vec![]; ins.len()];
    for (id, f) in rows.iter().enumerate() {
        let mut r = Map::new();
        for (&k, &a) in f {
            for j in 1..5 {
                if j > 1 && k[j] == k[j - 1] {
                    continue;
                }
                let mut z = k[1..].to_vec();
                z.remove(j - 1);
                let u = [z[0], z[1], z[2]];
                if let Some(list) = ix.get(&u) {
                    for &(l, n) in list {
                        put(&mut r, (l, k[0], k[j]), a * n);
                    }
                }
            }
        }
        for ((l, x, y), n) in r {
            bank[l].push((x, y, id, (n % P as i128) as i64));
        }
    }
    println!(
        "top bank {} {} terms {}",
        ins.len(),
        rows.len(),
        bank.iter().map(|r| r.len()).sum::<usize>()
    );
    let mut by = Map::<W, Vec<usize>>::new();
    for (i, g) in ins.iter().enumerate() {
        by.entry(wt(g.keys().next().unwrap(), 0))
            .or_default()
            .push(i);
    }
    let mut half = Map::<W, Vec<u32>>::new();
    for m in 0..65536 {
        half.entry(wt(&[], m)).or_default().push(m);
    }
    let mut cache = Map::<W, Vec<u32>>::new();
    let letters: Vec<_> = (0..32).map(|i| mul(0, i)).collect();
    assert!(letters.iter().all(|l| l.len() == 2));
    let log = std::fs::read_to_string("gd_prices.log").unwrap();
    let args: Vec<usize> = std::env::args()
        .skip(1)
        .map(|x| x.parse().unwrap())
        .collect();
    for (num, l) in log.lines().skip(1).enumerate() {
        let a = l
            .split_whitespace()
            .map(|s| s.parse::<usize>().unwrap())
            .collect::<Vec<_>>();
        if a[0] < args[0] || a[0] > args[1] {
            continue;
        }
        let w: W = std::array::from_fn(|j| a[j + 2] as i8);
        let mut src = Vec::new();
        for (&v, is) in &by {
            let y: W = std::array::from_fn(|i| w[i] - v[i]);
            let masks = cache.entry(y).or_insert_with(|| {
                let mut z = vec![];
                for (x, h) in &half {
                    if let Some(t) = half.get(&std::array::from_fn(|i| y[i] - x[i])) {
                        for &u in h {
                            for &v in t {
                                z.push(u + (v << 16))
                            }
                        }
                    }
                }
                z
            });
            for &m in masks.iter() {
                for &i in is {
                    src.push((m, i));
                }
            }
        }
        assert!(src.len() >= a[0]);
        let price = src.iter().map(|&(_, i)| bank[i].len()).sum::<usize>();
        if price > 15000000 {
            println!("hold {num} {w:?} price={price}");
            continue;
        }
        let mut data = Map::<(usize, u32), Map<usize, i64>>::new();
        for (s, &(m, i)) in src.iter().enumerate() {
            for &(x, y, id, n) in &bank[i] {
                for (l, h, j) in mul(m, y) {
                    if j > 1 {
                        continue;
                    }
                    for (r, k, t) in mul(l, x) {
                        if t > 1 {
                            continue;
                        }
                        let a = data.entry((id, r)).or_default().entry(s).or_default();
                        *a += n * h * k;
                    }
                }
            }
        }
        let mut cols = data
            .into_iter()
            .map(|((_, r), v)| {
                (
                    r.count_ones() + 2,
                    v.into_iter().filter(|z| z.1 % P != 0).collect::<Vec<_>>(),
                )
            })
            .filter(|x| !x.1.is_empty())
            .collect::<Vec<_>>();
        assert!(cols.len() <= a[1]);
        cols.sort_by_key(|v| v.1.len());
        let mut v = vec![vec![]; src.len()];
        let mut b = v.clone();
        let mut c0 = 0usize;
        let mut c1 = 0usize;
        let mut k = 0;
        let mut h = 0;
        for (d, z) in cols {
            let z0 = z
                .iter()
                .copied()
                .filter(|&(i, _)| src[i].0.count_ones() == d)
                .collect::<Vec<_>>();
            if k < a[0] && c0 < 15000000 {
                k += putrow(&mut v, z0, &mut c0);
            }
            if h < a[0] && c1 < 15000000 {
                h += putrow(&mut b, z, &mut c1);
            }
            if k == a[0] && h == a[0] {
                break;
            }
        }
        println!(
            "n={num} {w:?} input={} raw={} price={price} ranks={k}/{h} work={c0}/{c1}",
            a[0],
            src.len()
        );
        if (c0.max(c1) < 15000000 && k != h) || c0.max(c1) >= 15000000 {
            break;
        }
    }
}
const P: i64 = 2147483647;
fn putrow(base: &mut [Vec<(usize, i64)>], z: Vec<(usize, i64)>, c: &mut usize) -> usize {
    let mut a: Map<_, _> = z.into_iter().map(|(i, n)| (i, n % P)).collect();
    while let Some((&i, &s)) = a.first_key_value() {
        if base[i].is_empty() {
            let mut u = 1;
            for j in (0..31).rev() {
                u = u * u % P;
                if ((P - 2) >> j) & 1 != 0 {
                    u = u * s % P
                }
            }
            base[i] = a.into_iter().map(|(k, t)| (k, u * t % P)).collect();
            return 1;
        }
        if *c + base[i].len() > 15000000 {
            *c = 15000000;
            return 0;
        }
        *c += base[i].len();
        for &(k, t) in &base[i] {
            let q = a.entry(k).or_default();
            *q = (*q - s * t) % P;
            if *q == 0 {
                a.remove(&k);
            }
        }
    }
    0
}
