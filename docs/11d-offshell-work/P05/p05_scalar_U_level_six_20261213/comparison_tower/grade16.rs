use std::collections::{BTreeMap as M, BTreeSet};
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
fn rotate(x: u8, h: u8) -> (u8, i64) {
    let i = h % 4;
    let mut y = x;
    let mut f = 1;
    if i < 3 {
        let mut seq = Vec::new();
        for j in 0..5 {
            if x >> j & 1 == 1 {
                seq.push(if j == 3 {
                    i
                } else if j == i {
                    3
                } else {
                    j
                });
            }
        }
        for a in 0..seq.len() {
            for b in 0..a {
                if seq[b] > seq[a] {
                    f = -f
                }
            }
        }
        y = seq.iter().fold(0, |m, &j| m | (1 << j));
    }
    if h >= 4 {
        f *= sf(y & 16);
        y ^= 16;
    }
    (y, f)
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
fn grade(a: u8) -> i32 {
    (a & 15).count_ones() as i32 - 2
}
fn dom(w: W) -> bool {
    w.windows(2).all(|x| x[0] >= x[1])
}
fn plus(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] - b[i])
}
type Frag = (u8, u8, u8, i64);
type Bank = M<[u8; 3], Vec<Frag>>;
fn raise_inv(m: u8, k: usize) -> Option<(u8, i64)> {
    // e_i + e_5, e_i-e_5, e_i: inverse on resulting spin weight.
    let j = 1u8 << (k % 4);
    if m & j == 0 {
        return None;
    }
    let n = m ^ j;
    let f = sf(n & (j - 1));
    match k / 4 {
        0 if n & 16 != 0 => Some((n ^ 16, f * sf(n & 15))),
        1 if n & 16 == 0 => Some((n ^ 16, f * sf(n & 15))),
        2 => Some((n, f * sf(n))),
        _ => None,
    }
}
fn read() -> Bank {
    let mut mats = M::new();
    let s = std::fs::read_to_string(std::env::args().nth(1).unwrap()).unwrap();
    for ln in s.lines() {
        let n = ln
            .split_whitespace()
            .map(|s| s.parse::<i64>().unwrap())
            .collect::<Vec<_>>();
        for h in 0..8 {
            let mut sign = n[5];
            let k: [u8; 5] = std::array::from_fn(|i| {
                let (a, b) = rotate(n[i] as u8, h);
                sign *= b;
                a
            });
            let mut used = BTreeSet::new();
            for l in 1..5 {
                if used.insert(k[l]) {
                    let mut c = vec![k[0], k[l]];
                    for j in 1..5 {
                        if j != l {
                            c.push(k[j]);
                        }
                    }
                    c[2..].sort();
                    let mut push = |h: u8, y: &[u8], n: i64| {
                        let mut v = [y[2], y[3], y[4]];
                        v.sort();
                        if v.iter().map(|&j| grade(j)).sum::<i32>() >= 4 {
                            *mats.entry((v, y[0], y[1], h)).or_insert(0) += n
                        }
                    };
                    push(h, &c, sign);
                    for i in 0..5 {
                        if i > 2 && c[i] == c[i - 1] {
                            continue;
                        }
                        for t in 0..12 {
                            if let Some((q, a)) = raise_inv(c[i], t) {
                                let mut e = c.clone();
                                e[i] = q;
                                let mult = if i < 2 {
                                    1
                                } else {
                                    e[2..].iter().filter(|&&u| u == q).count() as i64
                                };
                                push(8 + h * 12 + t as u8, &e, sign * a * mult);
                            }
                        }
                    }
                }
            }
        }
    }
    let mut b = Bank::new();
    for ((c, i, j, h), n) in mats {
        if n != 0 {
            b.entry(c).or_default().push((i, j, h, n));
        }
    }
    b
}
type I = M<usize, i128>;
fn add(v: &mut I, k: usize, x: i128) {
    let a = v.entry(k).or_default();
    *a += x;
    if *a == 0 {
        v.remove(&k);
    }
}
fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}
fn exact(vs: &[I], n: usize) -> usize {
    let mut base = vec![I::new(); n];
    let mut rank = 0;
    for v in vs {
        let mut r = v.clone();
        while let Some((&i, &f)) = r.first_key_value() {
            let d = r.values().copied().fold(0, gcd);
            for x in r.values_mut() {
                *x /= d;
            }
            let f = f / d;
            if base[i].is_empty() {
                base[i] = r;
                rank += 1;
                break;
            }
            let g = base[i][&i];
            let h = gcd(f, g);
            for x in r.values_mut() {
                *x *= g / h
            }
            for (&j, &a) in &base[i] {
                add(&mut r, j, -(f / h) * a)
            }
        }
    }
    rank
}
fn main() {
    let bank = read();
    let mut th = M::<(i32, W), Vec<u32>>::new();
    let pos = (0u8..32)
        .filter(|&x| grade(x) > 0)
        .fold(0u32, |m, i| m | 1 << i);
    let mut masks = vec![(pos, 0)];
    for j in 0..32 {
        let g = grade(j).abs();
        let mut t: Vec<_> = masks
            .iter()
            .filter(|(_, d)| d + g <= 2)
            .map(|&(m, d)| (m ^ (1 << j), d + g))
            .collect();
        masks.append(&mut t)
    }
    for (m, d) in masks {
        th.entry((d, wt(&[], m))).or_default().push(m)
    }
    let mut targets = M::<W, usize>::new();
    let mut outputs = M::<u8, (i32, W)>::new();
    for term in bank.values() {
        for &(_, _, h, _) in term {
            let j = if h < 8 { h } else { (h - 8) / 12 };
            let mut u: W = std::array::from_fn(|i| if i == j as usize % 4 { 1 } else { 3 });
            if h >= 8 {
                u[((h - 8) % 4) as usize] -= 2;
            }
            outputs.insert(h, (i32::from(h < 8), u));
        }
    }
    for &(d, u) in outputs.values() {
        for (&(e, w), x) in &th {
            if d == e && dom(plus(u, w)) {
                *targets.entry(plus(u, w)).or_default() += x.len()
            }
        }
    }
    let mut jobs: Vec<_> = targets
        .into_iter()
        .map(|(w, n)| {
            let mut cs = vec![];
            for &c in bank.keys() {
                let d = c.iter().map(|&i| grade(i)).sum::<i32>() - 4;
                if let Some(ms) = th.get(&(d, sub(w, wt(&c, 0)))) {
                    for &m in ms {
                        cs.push((c, m))
                    }
                }
            }
            (n, w, cs)
        })
        .collect();
    jobs.sort_by_key(|x| x.0);
    let (lo, hi) = (
        std::env::args().nth(2).unwrap().parse::<usize>().unwrap(),
        std::env::args().nth(3).unwrap().parse::<usize>().unwrap(),
    );
    for (n, w, cs) in jobs {
        if n <= lo || n > hi {
            continue;
        }
        let mut t = M::new();
        for (&h, &(d, u)) in &outputs {
            if let Some(ms) = th.get(&(d, sub(w, u))) {
                for &m in ms {
                    t.insert((h, m), t.len());
                }
            }
        }
        assert_eq!(t.len(), n);
        let mut jets = vec![];
        let mut vert = vec![];
        let mut parity = vec![];
        let mut alt = vec![];
        for &(c, m) in &cs {
            let mut r = I::new();
            let mut x = I::new();
            let mut y = I::new();
            let mut v = I::new();
            for &(i, j, h, f) in &bank[&c] {
                for (l, g, e) in mul(m, j) {
                    for (k, u, d) in mul(l, i) {
                        let j = t[&(h, k)];
                        let val = (f * g * u) as i128;
                        if e + d == 0 {
                            add(&mut v, j, val)
                        }
                        if d < 2 && e < 2 {
                            add(&mut x, j, val)
                        }
                        if d != 1 && e != 1 {
                            add(&mut y, j, val)
                        }
                        if d * e == 0 {
                            add(&mut r, j + n * (d + e), val)
                        }
                    }
                }
            }
            jets.push(r);
            vert.push(v);
            parity.push(x);
            alt.push(y)
        }
        let r0 = exact(&vert, n);
        let rp = exact(&parity, n);
        let rq = exact(&alt, n);
        for j in 1..=3 {
            for v in &vert {
                jets.push(v.iter().map(|(&k, &a)| (j * n + k, a)).collect());
            }
        }
        let jr = exact(&jets, 4 * n);
        println!(
            "w={w:?} rows={n} cols={} origin={r0} parity={rp} other={rq} jet={jr} generators>={}",
            cs.len(),
            jr - 3 * r0
        );
        if jr - 3 * r0 > rp {
            break;
        }
    }
}
