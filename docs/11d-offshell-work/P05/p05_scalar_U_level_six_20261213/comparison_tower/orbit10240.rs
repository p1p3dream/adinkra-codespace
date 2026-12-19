// Joint 10240 ray witness: signed orbit reduction and integral substitution.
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
type Acts = Map<[u8; 3], Vec<(u8, u8, usize, i128)>>;
fn emit(ops: &Acts, k: [u8; 3], m: u32) -> Row {
    let mut z = Row::new();
    for &(i, j, l, a) in ops.get(&k).into_iter().flatten() {
        for (y, d) in c(m, j) {
            for (b, e) in c(y, i) {
                put(&mut z, (l << 32) | b as usize, a * d * e)
            }
        }
    }
    z
}
const MOD: i128 = (1i128 << 61) - 1;
fn sw(k: [u8; 3], m: u32, j: usize) -> (([u8; 3], u32), i128) {
    let mut s = 1;
    let mut f = |x: u8| {
        let t = (x >> j) & 3;
        if (t == 3) != (x & 1 == 1) {
            s = -s
        }
        if t == 1 || t == 2 {
            x ^ (3 << j)
        } else {
            x
        }
    };
    let mut a = k.map(&mut f);
    a.sort();
    let mut b = 0u32;
    let mut g = 1;
    for i in 0..32 {
        if m >> i & 1 == 1 {
            let l = f(i);
            g *= sgn(b >> l);
            b |= 1 << l
        }
    }
    ((a, b), s * g)
}
fn orbit(k: [u8; 3], m: u32, sg: i128) -> Map<([u8; 3], u32), i128> {
    let mut ans = Map::new();
    let mut todo = vec![((k, m), 1)];
    let mut zero = false;
    while let Some(((k, m), s)) = todo.pop() {
        if let Some(&t) = ans.get(&(k, m)) {
            zero |= t != s;
            continue;
        }
        ans.insert((k, m), s);
        for j in 1..4 {
            let (p, t) = sw(k, m, j);
            todo.push((p, t * s * sg));
        }
    }
    if zero {
        for v in ans.values_mut() {
            *v = 0;
        }
    }
    ans
}
fn main() {
    let mut ops = Acts::new();
    let mut jobs = 0usize;
    let mut bound = vec![];
    for dim in [10240] {
        let mut r = F::new();
        for line in std::fs::read_to_string(format!("row{dim}_0.tsv"))
            .unwrap()
            .lines()
        {
            let a = line
                .split_whitespace()
                .map(|x| x.parse::<i128>().unwrap())
                .collect::<Vec<_>>();
            r.insert(std::array::from_fn(|j| a[j] as u8), a[5]);
        }
        let mut b = Map::new();
        let mut q = vec![(r, 0)];
        let mut cnt = [0; 3];
        while let Some((v, d)) = q.pop() {
            if !pivot(&mut b, v.clone()) {
                continue;
            }
            for j in 0..5 {
                let nd = d + usize::from(j == 4);
                if nd < if dim == 1408 { 2 } else { 3 } {
                    q.push((lower(&v, j), nd));
                }
            }
            let l = bound.len();
            bound.push(d);
            cnt[d] += 1;
            for (key, value) in &v {
                for i in 1..5 {
                    if i > 1 && key[i] == key[i - 1] {
                        continue;
                    }
                    let mut w = key[1..].to_vec();
                    w.remove(i - 1);
                    let k: [u8; 3] = w.try_into().unwrap();
                    if wt(&k, 0).iter().sum::<i32>() < 9 {
                        continue;
                    }
                    ops.entry(k).or_default().push((key[0], key[i], l, *value));
                    jobs += 1;
                }
            }
        }
        println!("top counts {cnt:?} insertions {jobs}");
    }
    let core = (0..32u32)
        .filter(|i| i.count_ones() >= 3)
        .fold(0u32, |a, i| a | 1 << i);
    let mut z = Row::new();
    let mut rep = Map::new();
    for i in 1..5 {
        for j in i + 1..5 {
            let k = [30 ^ (1 << i) ^ (1 << j), 31, 31];
            let m = core | (1u32 << (1 + (1 << i))) | (1 << (1 + (1 << j)));
            let eps = if (i + j) % 2 == 1 { 1 } else { -1 };
            let s = eps
                * sgn(core & ((1 << (1 + (1 << i))) - 1))
                * sgn(core & ((1 << (1 + (1 << j))) - 1));
            assert_eq!(wt(&k, m), [9, 7, 7, 7, 7]);
            rep.insert((k, m), s);
            for (l, y) in emit(&ops, k, m) {
                put(&mut z, l, y * s)
            }
        }
    }
    let mut cand = vec![];
    for a in 0..32u8 {
        for d in a..32 {
            for e in d..32 {
                let k = [a, d, e];
                let w = wt(&k, 0);
                if w.iter().sum::<i32>() <= 9 {
                    continue;
                }
                let need: [i32; 5] = std::array::from_fn(|i| [9, 7, 7, 7, 7][i] - w[i]);
                for count in [18, 20, 22, 24] {
                    if 30 - (count - 16) < need.iter().sum::<i32>() {
                        continue;
                    }
                    enumerate(31, need, count, 0, k, &mut cand);
                }
            }
        }
    }
    println!("candidates {}", cand.len());
    let sg = (1..4)
        .map(|j| {
            let mut set = std::collections::BTreeSet::new();
            for (&(k, m), &s) in &rep {
                let (p, t) = sw(k, m, j);
                set.insert(s * t * rep[&p]);
            }
            assert_eq!(set.len(), 1);
            *set.first().unwrap()
        })
        .collect::<Vec<_>>();
    assert!(sg.iter().all(|&x| x == sg[0]));
    println!("sign {sg:?}");
    let mut tbl = Map::<usize, Row>::new();
    let mut orbs = vec![];
    let mut seen = std::collections::BTreeSet::new();
    for (k, m) in cand {
        if seen.contains(&(k, m)) {
            continue;
        }
        let o = orbit(k, m, sg[0]);
        seen.extend(o.keys().copied());
        if *o.values().next().unwrap() == 0 {
            continue;
        }
        let mut r = Row::new();
        for (&(k, m), &s) in &o {
            for (l, u) in emit(&ops, k, m) {
                put(&mut r, l, s * u)
            }
        }
        for (l, v) in r {
            put(tbl.entry(l).or_default(), orbs.len(), v)
        }
        orbs.push(o);
    }
    println!("orbits {} across {} outputs", orbs.len(), tbl.len());
    for (&l, &y) in &z {
        put(tbl.entry(l).or_default(), orbs.len(), y);
    }
    let mut data = tbl.values().cloned().collect::<Vec<_>>();
    data.sort_by_key(|r| r.len());
    let mut b = Map::<usize, Row>::new();
    let mut cost = 0;
    for mut r in data {
        while let Some((&j, &a)) = r.first_key_value() {
            if let Some(t) = b.get(&j) {
                cost += t.len();
                if cost > 15000000 {
                    println!("bounded {}", b.len());
                    return;
                }
                for (&l, &w) in t {
                    let h = (r.get(&l).copied().unwrap_or(0) - a * w).rem_euclid(MOD);
                    if h != 0 {
                        r.insert(l, h);
                    } else {
                        r.remove(&l);
                    }
                }
            } else {
                let mut inv = 1;
                let mut s = a.rem_euclid(MOD);
                let mut h = MOD - 2;
                assert_ne!(s, 0);
                while h > 0 {
                    if h % 2 == 1 {
                        inv = inv * s % MOD
                    }
                    s = s * s % MOD;
                    h /= 2;
                }
                for x in r.values_mut() {
                    *x = *x * inv % MOD
                }
                b.insert(j, r);
                break;
            }
        }
    }
    println!(
        "rank {} target pivot {} cost {cost}",
        b.len(),
        b.contains_key(&orbs.len())
    );
    if b.contains_key(&orbs.len()) {
        return;
    }
    let mut v = vec![0; orbs.len() + 1];
    v[orbs.len()] = 1;
    for (&i, t) in b.iter().rev() {
        v[i] = (-t.iter().map(|(&j, &y)| y * v[j] % MOD).sum::<i128>()).rem_euclid(MOD);
    }
    let mut den = 1;
    let mut rat = vec![];
    for x in v {
        let (mut r, mut a, mut s, mut y) = (MOD, x, 0, 1);
        while a > 1000000000 {
            let q = r / a;
            (r, a) = (a, r - q * a);
            (s, y) = (y, s - q * y);
        }
        let g = gcd(den, y);
        den = (den / g) * y.abs();
        rat.push((a, y));
    }
    let u = rat.iter().map(|&(a, y)| a * (den / y)).collect::<Vec<_>>();
    println!(
        "den={den} max={} used={}",
        u.iter().map(|x| x.abs()).max().unwrap(),
        u.iter().filter(|&&x| x != 0).count()
    );
    for row in tbl.values() {
        assert_eq!(row.iter().map(|(&i, &x)| x * u[i]).sum::<i128>(), 0);
    }
    let mut text = String::new();
    for (&(k, m), &s) in &rep {
        text.push_str(&format!("{} {} {} {} {m:08x}\n", den * s, k[0], k[1], k[2]));
    }
    for (o, a) in orbs.iter().zip(u) {
        if a == 0 {
            continue;
        }
        for (&(k, m), &s) in o {
            text.push_str(&format!("{} {} {} {} {m:08x}\n", a * s, k[0], k[1], k[2]));
        }
    }
    println!("exact full residual zero: {} terms", text.lines().count());
    std::fs::write(std::env::args().nth(1).unwrap(), text).unwrap();
}
fn enumerate(i: i32, w: [i32; 5], n: i32, m: u32, k: [u8; 3], out: &mut Vec<([u8; 3], u32)>) {
    if n == 0 {
        if w == [0; 5] {
            out.push((k, m))
        }
        return;
    }
    if i + 1 < n || w.iter().any(|x| x.abs() > n) {
        return;
    }
    let mut gs = (0..=i)
        .map(|x| 2 * x.count_ones() as i32 - 5)
        .collect::<Vec<_>>();
    gs.sort();
    if gs.iter().rev().take(n as usize).sum::<i32>() < w.iter().sum() {
        return;
    }
    enumerate(i - 1, w, n, m, k, out);
    enumerate(
        i - 1,
        std::array::from_fn(|j| w[j] - if i >> j & 1 == 1 { 1 } else { -1 }),
        n - 1,
        m | 1 << i,
        k,
        out,
    );
}
