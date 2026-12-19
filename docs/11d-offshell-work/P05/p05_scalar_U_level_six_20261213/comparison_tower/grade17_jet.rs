use std::collections::{BTreeMap as M, BTreeSet};
type R = M<usize, i64>;
type W = [i8; 4];
type Col = ([u8; 3], u32);
const P: i64 = 65521;
fn inc(r: &mut R, j: usize, x: i64) {
    let n = (r.get(&j).copied().unwrap_or(0) + x) % P;
    if n != 0 {
        r.insert(j, n);
    } else {
        r.remove(&j);
    }
}
fn inv(a: i64) -> i64 {
    let (mut v, mut c, mut d) = (a, 1, P - 2);
    while d != 0 {
        if d & 1 != 0 {
            c = c * v % P
        }
        d /= 2;
        v = v * v % P;
    }
    assert_eq!((a * c).rem_euclid(P), 1);
    c
}
fn ax(r: &mut R, t: &R, a: i64) {
    for (&i, &b) in t {
        inc(r, i, a * b);
    }
}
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
fn elim(b: &mut [R], mut x: R) -> bool {
    while let Some((&k, &v)) = x.first_key_value() {
        if b[k].is_empty() {
            let t = inv(v);
            for n in x.values_mut() {
                *n = *n * t % P;
            }
            b[k] = x;
            return true;
        }
        ax(&mut x, &b[k], -v);
    }
    false
}
fn main() {
    let mut terms = M::<[u8; 3], Vec<(u8, u8, u8, i64)>>::new();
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
                    let mut c = vec![];
                    for j in 1..5 {
                        if j != l {
                            c.push(k[j]);
                        }
                    }
                    c.sort();
                    if c.iter().map(|&x| grade(x)).sum::<i32>() < 5 {
                        continue;
                    }
                    terms
                        .entry([c[0], c[1], c[2]])
                        .or_default()
                        .push((k[0], k[l], h, sign));
                }
            }
        }
    }
    let pos = (0u8..32)
        .filter(|&x| grade(x) > 0)
        .fold(0u32, |m, i| m | 1 << i);
    let mut src = M::<W, Vec<Col>>::new();
    let mut tgt = M::<W, M<(u8, u32), usize>>::new();
    let mut zero = vec![0u32];
    for i in 0..32 {
        if grade(i) == 0 {
            let mut t = zero.iter().map(|m| m | (1 << i)).collect();
            zero.append(&mut t);
        }
    }
    for &z in &zero {
        let top = pos | z;
        for h in 0..8 {
            let w: W = std::array::from_fn(|j| if j == h as usize % 4 { 1 } else { 3 });
            let tw = wt(&[], top);
            let u = std::array::from_fn(|i| w[i] + tw[i]);
            if dom(u) {
                let t = tgt.entry(u).or_default();
                t.insert((h, top), t.len());
            }
        }
        for &c in terms.keys() {
            let g = c.iter().map(|&i| grade(i)).sum::<i32>();
            for d in 0..=32 {
                if !(d == 32 && g == 5 || d != 32 && g == 6 && grade(d).abs() == 1) {
                    continue;
                }
                let m = if d == 32 { top } else { top ^ (1 << d) };
                let u = wt(&c, m);
                if dom(u) {
                    src.entry(u).or_default().push((c, m));
                }
            }
        }
    }
    let mut gs = tgt.into_iter().collect::<Vec<_>>();
    gs.sort_by_key(|(_, t)| t.len());
    for (w, t) in gs {
        let n = t.len();
        let mut b = vec![R::new(); 4 * n];
        let mut jets = vec![];
        let xs = &src[&w];
        for &(c, m) in xs {
            let mut r = R::new();
            for &(i, j, h, f) in &terms[&c] {
                for (y, g, e) in mul(m, j) {
                    for (z, q, d) in mul(y, i) {
                        if z & pos != pos || e * d != 0 {
                            continue;
                        }
                        let k = t[&(h, z)];
                        inc(&mut r, k + n * (e + d), f * g * q);
                    }
                }
            }
            let lo = r
                .iter()
                .filter(|&(&i, _)| i < n)
                .map(|(&j, &x)| (j, x))
                .collect::<R>();
            elim(&mut b, lo);
            jets.push(r);
        }
        let r0 = b.iter().filter(|x| !x.is_empty()).count();
        for j in 0..n {
            if !b[j].is_empty() {
                for d in 1..=3 {
                    b[j + d * n] = b[j].iter().map(|(k, y)| (k + d * n, *y)).collect();
                }
            }
        }
        for j in 0..n {
            b[j].clear();
        }
        let mut mu = 0;
        for x in jets {
            mu += usize::from(elim(&mut b, x));
        }
        println!("{w:?} {} x {} rank0={r0} mu={mu}", n, xs.len());
        if mu > n {
            break;
        }
    }
}
