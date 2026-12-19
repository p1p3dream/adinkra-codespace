// Second route. Enumerate opposite chirality Fock weights and multiply by
// Lambda^2(16) via the alternating-square trace. Weyl denominator differences.
// Direct doubled-weight and Weyl checks, independent of price tables.
use std::collections::BTreeMap as B;
fn weyl<const N: usize>(w: [i64; N], b: bool) -> i128 {
    let mut num = 1i128;
    let mut den = 1i128;
    for i in 0..N {
        let r = 2 * (N - i - 1) as i128 + b as i128;
        let x = r + w[i] as i128;
        if b {
            num *= x;
            den *= r;
        }
        for j in 0..i {
            let s = 2 * (N - j - 1) as i128 + b as i128;
            let y = s + w[j] as i128;
            num *= y * y - x * x;
            den *= s * s - r * r;
        }
    }
    assert_eq!(num % den, 0);
    num / den
}

type W = [i64; 5];
type M = B<W, i64>;
fn add(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn m(a: &M, w: W) -> i64 {
    a.get(&w).copied().unwrap_or(0)
}
fn label(s: &str) -> W {
    std::array::from_fn(|i| s.as_bytes()[i] as i64 - if s.as_bytes()[i] == 97 { 87 } else { 48 })
}
fn sub(x: W, y: W) -> bool {
    (0..5).all(|i| x[i] >= y[i] && (x[i] - y[i]) % 2 == 0 && (i == 4 || y[i] >= x[i + 1]))
}
fn tot(c: &M, b: bool) -> i128 {
    c.iter()
        .map(|(&x, &n)| n as i128 * weyl(x, b) * if b || x[4] == 0 { 1 } else { 2 })
        .sum()
}
fn main() {
    let s: Vec<W> = (0u32..32)
        .filter(|u| u.count_ones() % 2 == 1)
        .map(|u| std::array::from_fn(|i| 1 - 2 * ((u >> i) & 1) as i64))
        .collect();
    let mut e = M::from([([0; 5], 1)]);
    for &a in &s {
        for (x, n) in e.clone() {
            *e.entry(add(x, a)).or_default() += n;
        }
    }
    let mut x = M::new();
    for &a in &s {
        for &z in &s {
            *x.entry(add(a, z)).or_default() += 1;
        }
        *x.entry(add(a, a)).or_default() -= 1;
    }
    assert_eq!(x.values().sum::<i64>(), 240);
    let mut h = M::new();
    for (w, n) in e {
        for (&v, &k) in &x {
            assert_eq!(k % 2, 0);
            if k != 0 {
                *h.entry(add(w, v)).or_default() += n * (k / 2);
            }
        }
    }
    // Only points at or above the dominant prefix bounds can later reach it.
    for i in 0..5 {
        for j in i + 1..5 {
            for t in [-2, 2] {
                let mut d = [0; 5];
                d[i] = -2;
                d[j] = t;
                let mut z = M::new();
                for (w, k) in h {
                    for (u, a) in [(w, k), (add(w, d), -k)] {
                        if u.iter()
                            .scan(0, |p, v| {
                                *p += v;
                                Some(*p)
                            })
                            .all(|p| p >= 0)
                        {
                            *z.entry(u).or_default() += a;
                        }
                    }
                }
                z.retain(|_, n| *n != 0);
                h = z;
            }
        }
    }
    h.retain(|w, _| w[4] >= 0 && w.windows(2).all(|v| v[0] >= v[1]));
    assert_eq!(h.len(), 81);
    assert_eq!(tot(&h, false), 7864320);
    let mut ws = vec![];
    for i in 0..=13 {
        for j in (0..=i).filter(|j| (i - j) % 2 == 0) {
            for k in (0..=j).filter(|k| (j - k) % 2 == 0) {
                for l in (0..=k).filter(|l| (k - l) % 2 == 0) {
                    for t in (0..=l).filter(|t| (l - t) % 2 == 0) {
                        ws.push([i, j, k, l, t]);
                    }
                }
            }
        }
    }
    let restrict = |a: &M, w| {
        a.iter()
            .filter(|(x, _)| sub(**x, w))
            .map(|(_, n)| *n)
            .sum::<i64>()
    };
    let mut p = M::new();
    let mut g = M::new();
    for &w in ws.iter().rev() {
        let d = m(&h, w) - restrict(&p, w);
        if d > 0 {
            p.insert(w, d);
        } else if d < 0 {
            g.insert(w, -d);
        }
    }
    assert_eq!(tot(&g, false), 302852);
    let mut a = M::new();
    let mut k = M::new();
    let mut u = M::new();
    let mut v = M::new();
    let raw = include_str!("char120_exact.rs")
        .split("for line in \"")
        .nth(1)
        .unwrap()
        .split('"')
        .next()
        .unwrap();
    for l in raw.lines() {
        let mut t = l.split_whitespace();
        let q = match t.next().unwrap() {
            "u" => &mut u,
            "v" => &mut v,
            "k" => &mut k,
            "a" => &mut a,
            _ => unreachable!(),
        };
        q.insert(label(t.next().unwrap()), t.next().unwrap().parse().unwrap());
    }
    let mut dual = 0;
    for &w in &ws {
        let r = m(&h, w) - restrict(&a, w);
        assert!(r >= 0 && r <= restrict(&k, w));
        dual += m(&h, w) * (m(&v, w) - m(&u, w));
        let mut z = 0;
        let mut z0 = 0;
        let mut full = true;
        for &y in &ws {
            if sub(w, y) {
                z += m(&v, y);
                z0 += m(&u, y);
                full &= h.contains_key(&y);
            }
        }
        assert!(z as i128 <= weyl(w, true));
        assert!(!full || z <= z0);
    }
    assert_eq!(tot(&k, true), 1416986);
    assert_eq!(dual, 1416986);
    println!("opposite Fock plus exterior square: H={} dim={} direct triangular cover d={} K={} dual={} columns={}",h.len(),tot(&h,false),tot(&g,false),tot(&k,true),dual,ws.len());
}
