// Independent verifier: row contractions, opposite parity, descending exterior order.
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
fn sign(b: u32) -> i128 {
    if b.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn act(m: u32, i: u8) -> Vec<(u32, i128)> {
    let mut ans = vec![];
    let a = 1u32 << i;
    let b = 1u32 << (31 - i);
    if m & a != 0 {
        ans.push((m ^ a, sign(m & !(a | (a - 1)))))
    }
    let mut f = 1;
    for p in 0..5 {
        if i >> p & 1 == 1 {
            f *= sign(((31 - i) & ((1 << p) - 1)) as u32)
        }
    }
    let n = i.count_ones();
    if (n * (n + 1) / 2 + 1 + 5 - n) % 2 != 0 {
        f = -f
    }
    if m & b == 0 {
        ans.push((m ^ b, f * sign(m & !(b | (b - 1)))))
    }
    ans
}
type Raw = ([u8; 3], u32);
type Row = Map<usize, i128>;
fn wt(k: [u8; 3], t: u32) -> [i32; 5] {
    std::array::from_fn(|j| {
        k.into_iter()
            .chain((0u8..32).filter(|&d| t >> d & 1 == 1))
            .map(|x| if x >> j & 1 == 1 { 1 } else { -1 })
            .sum()
    })
}
fn choose(i: i32, rem: [i32; 5], n: i32, m: u32, k: [u8; 3], out: &mut Vec<Raw>) {
    if n == 0 {
        if rem == [0; 5] {
            out.push((k, m))
        }
        return;
    }
    if i + 1 < n || rem.iter().any(|x| x.abs() > n) {
        return;
    }
    let mut g = (0..=i)
        .map(|x| 2 * x.count_ones() as i32 - 5)
        .collect::<Vec<_>>();
    g.sort();
    if g.iter().rev().take(n as usize).sum::<i32>() < rem.iter().sum() {
        return;
    }
    choose(i - 1, rem, n, m, k, out);
    choose(
        i - 1,
        std::array::from_fn(|j| rem[j] - if i >> j & 1 == 1 { 1 } else { -1 }),
        n - 1,
        m | 1 << i,
        k,
        out,
    );
}
fn jet(m: u32, i: u8) -> Vec<(u32, i128, u8)> {
    let a = 1 << i;
    let mut z = vec![];
    if m & a != 0 {
        z.push((m ^ a, sign(m & (a - 1)), 0))
    }
    if i & 1 == 0 {
        let b = 1 << (30 - i);
        if m & b == 0 {
            z.push((m | b, -sign((i & 21) as u32) * sign(m & (b - 1)), 1))
        }
    }
    z
}
fn main() {
    let v = ([31u8; 3], 0xeeeaeaaau32);
    assert_eq!(v.1.count_ones(), 20);
    assert_eq!(wt(v.0, v.1), [15, 7, 5, 5, 5]);
    let mut corr = vec![];
    for a in 0..32 {
        for b in a..32 {
            for c in b..32 {
                let k = [a, b, c];
                let w = wt(k, 0);
                if w.iter().sum::<i32>() < 11 {
                    continue;
                }
                choose(
                    31,
                    std::array::from_fn(|j| [13, 7, 5, 5, 5][j] - w[j]),
                    22,
                    0,
                    k,
                    &mut corr,
                );
            }
        }
    }
    assert_eq!(corr.len(), 10);
    for &(k, m) in &corr {
        println!("correction {k:?} {m:08x}");
    }
    corr.push(v);
    let mut equations = vec![];
    for (file, depth) in [
        ("row1408_0.tsv", 2),
        ("row1408_1.tsv", 2),
        ("function3520.tsv", 3),
    ] {
        let mut seed = F::new();
        for line in std::fs::read_to_string(file).unwrap().lines() {
            let a = line
                .split_whitespace()
                .map(|x| x.parse::<i128>().unwrap())
                .collect::<Vec<_>>();
            seed.insert(std::array::from_fn(|j| a[j] as u8), a[5]);
        }
        let mut q = std::collections::VecDeque::from([(seed, 0, String::from("r"))]);
        let mut b = Map::new();
        let mut cnt = [0; 3];
        let mut seen = 0;
        while let Some((f, d, path)) = q.pop_front() {
            if !pivot(&mut b, f.clone()) {
                continue;
            }
            cnt[d] += 1;
            for j in 0..5 {
                let nd = d + usize::from(j == 4);
                if nd < depth {
                    q.push_back((lower(&f, j), nd, format!("{path}{j}")));
                }
            }
            let mut ray = Map::new();
            let mut tbl = Map::<u32, Row>::new();
            for (&u, &a) in &f {
                for pos in 1..5 {
                    if pos > 1 && u[pos] == u[pos - 1] {
                        continue;
                    }
                    let i = u[0];
                    let j = u[pos];
                    let mut t = u[1..].to_vec();
                    t.remove(pos - 1);
                    for (id, &(k, m)) in corr.iter().enumerate() {
                        if k != t.as_slice() {
                            continue;
                        }
                        if id == 10 {
                            for (n, s) in act(m, j) {
                                for (r, w) in act(n, i) {
                                    put(&mut ray, r, a * s * w);
                                    seen += 1;
                                }
                            }
                        }
                        if depth == 3 && d < 2 {
                            for (n, s, e) in jet(m, j) {
                                for (r, w, h) in jet(n, i) {
                                    if e + h == u8::from(id == 10) {
                                        put(tbl.entry(r).or_default(), id, a * s * w);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            assert!(ray.is_empty());
            for (m, r) in tbl {
                if !r.is_empty() {
                    equations.push((path.clone(), m, r));
                }
            }
        }
        println!("{file} basis {cnt:?} signed parity terms {seen}, residual zero");
    }
    let mut b = Map::<usize, (Row, Row)>::new();
    let mut cert = None;
    equations.sort_by_key(|a| a.2.len());
    for (id, (_, _, r)) in equations.iter().enumerate() {
        let mut r = r.clone();
        let mut v = Row::from([(id, 1)]);
        while let Some((&j, &u)) = r.first_key_value() {
            if let Some((t, y)) = b.get(&j) {
                let a = t[&j];
                for (s, q) in [(&mut r, t), (&mut v, y)] {
                    for x in s.values_mut() {
                        *x *= a
                    }
                    for (&l, &x) in q {
                        put(s, l, -x * u)
                    }
                }
                let g = r.values().chain(v.values()).copied().fold(0, gcd);
                for x in r.values_mut().chain(v.values_mut()) {
                    *x /= g
                }
            } else {
                b.insert(j, (r, v));
                break;
            }
        }
    }
    if let Some((_, mut y)) = b.remove(&10) {
        let g = y.values().copied().fold(0, gcd);
        let mut t = Row::new();
        for (j, x) in &mut y {
            *x /= g;
            let (w, m, r) = &equations[*j];
            println!("dual {x} {w} {m:08x} {r:?}");
            for (&l, &d) in r {
                put(&mut t, l, *x * d)
            }
        }
        cert = Some(t);
    }
    println!(
        "{} equations, rank {} on corrections, signed separator {cert:?}",
        equations.len(),
        b.len()
    );
    assert_eq!(cert.unwrap().keys().copied().collect::<Vec<_>>(), vec![10]);
}
