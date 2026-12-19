// Spin(10) half-spin exterior highest lines and the five lowest probes.
use std::collections::BTreeSet;
fn dim(w: [i128; 5]) -> i128 {
    let r = [8i128, 6, 4, 2, 0];
    let mut u = 1i128;
    let mut d = 1i128;
    for i in 0..5 {
        for j in i + 1..5 {
            u *= (w[i] as i128 + r[i]).pow(2) - (w[j] as i128 + r[j]).pow(2);
            d *= r[i] * r[i] - r[j] * r[j];
        }
    }
    assert!(u > 0 && u % d == 0);
    u / d
}
use std::collections::BTreeMap as M;
type R = M<usize, i128>;
const P: i128 = 65521;
fn inc(r: &mut R, i: usize, f: i128) {
    let a = r.entry(i).or_default();
    *a = (*a + f);
    if *a == 0 {
        r.remove(&i);
    }
}
fn sg(k: usize) -> i128 {
    1 - 2 * (k.count_ones() as i128 % 2)
}
fn act(m: usize, a: usize) -> Option<(usize, i128)> {
    let ann = a.count_ones() % 2 == 1;
    let pos = if ann { 31 ^ a } else { a };
    let bit = 1 << (pos / 2);
    if (m & bit != 0) != ann {
        return None;
    }
    Some((
        m ^ bit,
        sg(m & (bit - 1)) * if ann { sg(a & 21) } else { 1 },
    ))
}
fn raise(r: R, root: usize, even: &[usize]) -> R {
    let mut out = R::new();
    for (m, v) in r {
        for &a in even {
            if m >> (a / 2) & 1 == 0 {
                continue;
            }
            let b = if root == 4 {
                if a & 24 != 0 {
                    continue;
                }
                a + 24
            } else {
                if a >> root & 3 != 2 {
                    continue;
                }
                a ^ (3 << root)
            };
            let (x, f) = (m ^ (1 << (a / 2)), sg(m & ((1 << (a / 2)) - 1)));
            if let Some((y, g)) = act(x, b) {
                inc(&mut out, y, v * f * g)
            }
        }
    }
    out
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn verify(n: usize, eq: M<(usize, usize, usize), R>) {
    let mut piv = M::<usize, R>::new();
    for mut r in eq.values().rev().cloned() {
        while let Some((&i, &v)) = r.last_key_value() {
            let g = r.values().copied().fold(0, gcd);
            for x in r.values_mut() {
                *x /= g;
            }
            if let Some(p) = piv.get(&i) {
                let c = p[&i];
                for x in r.values_mut() {
                    *x *= c;
                }
                for (&j, &x) in p {
                    inc(&mut r, j, -v / g * x);
                }
            } else {
                piv.insert(i, r);
                break;
            }
        }
    }
    let mut seeds = vec![];
    for j in 0..n {
        if piv.contains_key(&j) {
            continue;
        }
        let mut v = vec![0i128; n];
        v[j] = 1;
        for (&i, r) in &piv {
            let a = r.iter().map(|(&l, &x)| x * v[l]).sum::<i128>();
            let d = gcd(r[&i], a);
            for c in &mut v {
                *c *= r[&i] / d;
            }
            v[i] = -a / d;
        }
        for r in eq.values() {
            assert_eq!(r.iter().map(|(&l, &x)| x * v[l]).sum::<i128>(), 0);
        }
        assert_ne!(v[j], 0);
        seeds.push((j, v));
    }
    println!(
        "rank {} null {} equations {} basis {seeds:?}",
        piv.len(),
        seeds.len(),
        eq.len()
    );
}
type Letter = Vec<(usize, usize, i128)>;
fn one(i: usize) -> Letter {
    if i == 4 {
        vec![(16, 0, 1)]
    } else {
        vec![(1 << i, 0, 1), ((1 << i) | 16, 1, -1)]
    }
}
fn two(i: usize, j: usize) -> Letter {
    assert!(i != j);
    let a = (1 << i) | (1 << j);
    let s = if i < j { 1 } else { -1 };
    if a & 16 != 0 {
        vec![(a, 0, s)]
    } else {
        vec![(a, 0, s), (a | 16, 1, -s)]
    }
}
fn main() {
    let even = (0usize..32)
        .filter(|x| x.count_ones() % 2 == 0)
        .collect::<Vec<_>>();
    let mut tabs = M::<[i128; 5], Vec<(usize, usize)>>::new();
    for m in 0..65536usize {
        let wt: [i128; 5] = std::array::from_fn(|i| {
            even.iter()
                .filter(|&&k| m >> (k / 2) & 1 != 0)
                .map(|a| if a >> i & 1 == 1 { 1 } else { -1 })
                .sum()
        });
        for h in 0..5 {
            let mut u = wt.map(|x| x + 4);
            u[4] -= 2 * h as i128;
            if u[..4].windows(2).all(|w| w[0] >= w[1]) && u[3] >= u[4].abs() {
                tabs.entry(u).or_default().push((h, m));
            }
        }
    }
    let mut var = 0;
    println!("weights={}", tabs.len());
    for (u, vs) in tabs {
        if ![[2, 2, 2, 0, 0], [3, 1, 1, 1, 1], [3, 1, 1, 1, -1]].contains(&u) {
            continue;
        }
        let n = vs.len();
        var += n;
        let mut eq = M::<(usize, usize, usize), R>::new();
        for (i, &(h, m)) in vs.iter().enumerate() {
            for j in 0..5 {
                let mut r = R::from([(m, 1)]);
                let l = match j {
                    3 => h,
                    4 => 4 - h,
                    _ => 0,
                };
                for _ in 0..=l {
                    r = raise(r, j, &even)
                }
                for (t, y) in r {
                    inc(eq.entry((j, h, t)).or_default(), i, y)
                }
            }
            for (a, d, f) in [(0, 0, 1), (16, 1, -1)] {
                if let Some((o, c)) = act(m, a) {
                    inc(eq.entry((5, h + d, o)).or_default(), i, c * f);
                }
            }
            let mut read = |id: usize, a: Letter, b: Letter| {
                for &(j, s, x) in &b {
                    if let Some((p, f)) = act(m, j) {
                        for &(k, t, y) in &a {
                            if let Some((q, g)) = act(p, k) {
                                inc(eq.entry((id, h + s + t, q)).or_default(), i, f * g * x * y);
                            }
                        }
                    }
                }
            };
            for j in 0..5 {
                for k in 0..5 {
                    if j == k {
                        continue;
                    }
                    if j < k {
                        read(6 + 5 * j + k, one(j), one(k));
                    }
                    read(40 + 5 * j + k, one(j), two(j, k));
                    for l in j + 1..5 {
                        if l == k {
                            continue;
                        }
                        let id = 70 + j * 25 + k * 5 + l;
                        read(id, one(j), two(l, k));
                        read(id, one(l), two(j, k));
                    }
                }
            }
        }
        println!("weight {u:?} columns {vs:?}");
        verify(n, eq);
    }
}
