// Flat of all nonzero support rows; columns in [-1,1]. Integer elimination only.
use std::collections::{BTreeMap, BTreeSet};
type W = [i64; 5];
type R = Vec<W>;
fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}
fn pivot(a: W) -> usize {
    a.iter().position(|&x| x != 0).unwrap()
}
fn norm(a: W) -> W {
    let mut g = a.iter().copied().fold(0, gcd);
    if g == 0 {
        return a;
    }
    if a[pivot(a)] < 0 {
        g = -g;
    }
    a.map(|x| x / g)
}
fn clear(v: W, b: W) -> W {
    let j = pivot(b);
    if v[j] == 0 {
        return v;
    }
    norm(std::array::from_fn(|k| b[j] * v[k] - v[j] * b[k]))
}
fn push(q: &R, mut a: W) -> R {
    for &b in q {
        a = clear(a, b);
    }
    if a == [0; 5] {
        return q.clone();
    }
    a = norm(a);
    let mut r: R = q.iter().map(|&b| clear(b, a)).collect();
    r.push(a);
    r.sort_by_key(|&b| pivot(b));
    r
}
fn nz(a: W) -> usize {
    a.iter().filter(|&&l| l != 0).count()
}
fn permutations(p: &mut [usize; 5], i: usize, out: &mut Vec<[usize; 5]>) {
    if i == 5 {
        out.push(*p);
        return;
    }
    for k in i..5 {
        p.swap(i, k);
        permutations(p, i + 1, out);
        p.swap(i, k);
    }
}

fn dot(a: W, b: W) -> i64 {
    (0..5).map(|i| a[i] * b[i]).sum()
}
fn unit(i: usize) -> W {
    std::array::from_fn(|j| (i == j) as i64)
}
fn spaces() -> Vec<(usize, bool, R)> {
    include_str!("ten_m5flat.log")
        .lines()
        .enumerate()
        .filter(|(_, l)| l.starts_with("k2 ") || l.starts_with("k3 "))
        .map(|(i, l)| {
            let a: Vec<i64> = l
                .split("rows=")
                .nth(1)
                .unwrap()
                .split(|c| ", []".contains(c))
                .filter_map(|x| x.parse().ok())
                .collect();
            (
                i + 1,
                l.contains("pure1") && i + 1 != 17,
                a.chunks(5).map(|v| v.try_into().unwrap()).collect(),
            )
        })
        .collect()
}
fn support(r: &R) -> R {
    (1..243)
        .map(|mut k| {
            std::array::from_fn(|_| {
                let x = k % 3;
                k /= 3;
                [0, 1, -1][x as usize]
            })
        })
        .filter(|&a| norm(a) == a && push(r, a) == *r)
        .collect()
}
fn rank(rr: &R) -> usize {
    rr.iter().fold(vec![], |r, &a| push(&r, a)).len()
}
fn kernel(r: &R) -> R {
    let d: i64 = r.iter().map(|&a| a[pivot(a)]).product();
    (0..5)
        .filter(|i| r.iter().all(|&a| pivot(a) != *i))
        .map(|i| {
            let mut v = unit(i).map(|x| x * d);
            for &a in r {
                let j = pivot(a);
                v[j] = -a[i] * d / a[j];
            }
            norm(v)
        })
        .collect()
}
fn det(a: &[Vec<i64>]) -> i64 {
    if a.is_empty() {
        return 1;
    }
    (0..a.len())
        .map(|i| {
            (1 - 2 * (i as i64 % 2))
                * a[0][i]
                * det(&a[1..]
                    .iter()
                    .map(|v| {
                        v.iter()
                            .enumerate()
                            .filter(|(j, _)| *j != i)
                            .map(|(_, &x)| x)
                            .collect()
                    })
                    .collect::<Vec<_>>())
        })
        .sum()
}
fn index(rows: &R) -> i64 {
    (0..32usize)
        .filter(|m| m.count_ones() as usize == rows.len())
        .map(|m| {
            det(&rows
                .iter()
                .map(|a| (0..5).filter(|i| (m >> i) & 1 == 1).map(|i| a[i]).collect())
                .collect::<Vec<_>>())
        })
        .fold(0, gcd)
}
fn indices(r: &R, s: &R) -> BTreeSet<i64> {
    (0..1usize << s.len())
        .filter(|m| m.count_ones() as usize == r.len())
        .map(|m| {
            s.iter()
                .enumerate()
                .filter(|(i, _)| m >> i & 1 == 1)
                .map(|(_, &a)| a)
                .collect::<R>()
        })
        .filter(|a| a.iter().any(|&w| nz(w) % 2 == 1))
        .map(|a| index(&a))
        .filter(|i| *i > 0)
        .collect()
}
fn mv(s: W, a: W) -> W {
    s.map(|x| x.signum() * a[x.unsigned_abs() as usize - 1])
}
fn sym(r: &R) -> (R, usize, usize, BTreeSet<(W, W)>, BTreeSet<(W, R)>) {
    let k = kernel(r);
    let mut perms = vec![];
    permutations(&mut [0, 1, 2, 3, 4], 0, &mut perms);
    let mut all = vec![];
    let mut aut = BTreeSet::new();
    let mut refs = BTreeSet::new();
    let mut lengths = BTreeSet::new();
    let mut roots = BTreeSet::new();
    for p in perms {
        for mask in 0..32u32 {
            let s = std::array::from_fn(|i| (1 + p[i] as i64) * (1 - 2 * ((mask >> i) & 1) as i64));
            let b: R = k.iter().map(|&a| mv(s, a)).collect();
            if !r.iter().all(|&a| b.iter().all(|&v| dot(a, v) == 0)) {
                continue;
            }
            all.push(s);
            if mask.count_ones() % 2 != 0 {
                continue;
            }
            if !aut.insert(b.clone()) {
                continue;
            }
            let diff: R = b
                .iter()
                .zip(&k)
                .map(|(v, w)| std::array::from_fn(|i| v[i] - w[i]))
                .collect();
            if rank(&diff) != 1 {
                continue;
            }
            // An H-root must be the restriction of a D root and change sign under its reflection.
            for i in 0..5 {
                for j in i + 1..5 {
                    for e in [-1, 1] {
                        let alpha = |v: &W| v[i] + e * v[j];
                        if k.iter().any(|v| alpha(v) != 0)
                            && k.iter().zip(&b).all(|(v, w)| alpha(v) + alpha(w) == 0)
                        {
                            refs.insert(b.clone());
                            let h = diff.iter().find(|v| **v != [0; 5]).unwrap();
                            let d = alpha(h);
                            if h.iter().any(|x| 2 * x % d != 0) {
                                continue;
                            }
                            let h = h.map(|x| 2 * x / d);
                            let mut used = BTreeMap::new();

                            let mut labels = BTreeMap::new();
                            for t in 0..5 {
                                for sign in [-1, 1] {
                                    let w: Vec<_> = k.iter().map(|v| sign * v[t]).collect();
                                    *labels.entry(w.clone()).or_insert(0) += 1;
                                    if sign * h[t] > 0 {
                                        *used
                                            .entry(
                                                w.iter()
                                                    .zip(&k)
                                                    .map(|(u, v)| u - alpha(v))
                                                    .collect::<Vec<_>>(),
                                            )
                                            .or_insert(0) += 1;
                                    }
                                }
                            }
                            if used.iter().any(|(a, v)| labels.get(a).unwrap_or(&0) < v) {
                                continue;
                            }
                            let base = k
                                .iter()
                                .map(|v| std::array::from_fn(|i| 2 * v[i] - alpha(v) * h[i]))
                                .fold(vec![], |u, v| push(&u, v));
                            lengths.insert((norm(h), h.map(i64::abs)));
                            roots.insert((norm(h), base));
                        }
                    }
                }
            }
        }
    }
    (all, aut.len(), refs.len(), lengths, roots)
}
// plane factors, rank r. C=2 for a strictly positive relation, 1 for no coloop but zero limit.
fn circuit(k: &R, m: W, l: i64) -> (usize, usize) {
    let v: R = (0..5)
        .filter(|&i| m[i].abs() == l)
        .map(|i| {
            std::array::from_fn(|j| {
                if j < k.len() {
                    k[j][i] * m[i].signum()
                } else {
                    0
                }
            })
        })
        .collect();
    let r = rank(&v);
    if r == v.len() {
        return (r, 0);
    }
    let mut full = 0;
    let mut pos = 0;
    for mask in 1..1usize << v.len() {
        let ix: Vec<usize> = (0..v.len()).filter(|i| mask >> i & 1 == 1).collect();
        let sub: R = ix.iter().map(|&i| v[i]).collect();
        if rank(&sub) + 1 != sub.len() {
            continue;
        }
        let t = (0..k.len()).fold(vec![], |u, i| {
            push(
                &u,
                std::array::from_fn(|j| if j < sub.len() { sub[j][i] } else { 0 }),
            )
        });
        let null = kernel(&t);
        let w = null
            .iter()
            .find(|w| w[..sub.len()].iter().any(|&x| x != 0))
            .unwrap();
        if nz(*w) != sub.len() {
            continue;
        }
        full |= mask;
        if w.iter().all(|&x| x >= 0) {
            pos |= mask
        }
    }
    (
        r,
        if pos + 1 == 1 << v.len() {
            2
        } else if full + 1 == 1 << v.len() {
            1
        } else {
            0
        },
    )
}
fn red(x: i64, n: i64) -> i64 {
    (x + n / 2).rem_euclid(n) - n / 2
}
fn signed(m: W) -> W {
    let mut x = m.map(i64::abs);
    x.sort();
    x
}
fn points(r: &R, p: i64, n: i64) -> Vec<W> {
    // Saturate a basis of the Lie kernel at p by reducing its index.
    // Parameterize via generators of the Lie kernel spanning modulo p.
    let mut k = kernel(r);
    while index(&k) % p == 0 {
        let old = index(&k);
        for j in 1..p.pow(k.len() as u32) {
            let mut v = [0; 5];
            let mut idx = 0;
            for (i, a) in k.iter().enumerate() {
                let d = j / p.pow(i as u32) % p;
                if d != 0 {
                    idx = i
                }
                for h in 0..5 {
                    v[h] += a[h] * d
                }
            }
            if v.iter().all(|y| y % p == 0) {
                k[idx] = v.map(|y| y / p);
                break;
            }
        }
        assert!(index(&k) < old);
    }
    let mut out = vec![];
    for mut j in 1..n.pow(k.len() as u32) {
        let mut m = [0; 5];
        for v in &k {
            let a = j % n;
            j /= n;
            for i in 0..5 {
                m[i] += v[i] * a;
            }
        }
        let m = m.map(|x| red(x, n));
        if m != [0; 5] && m[pivot(m)] > 0 && m.iter().any(|x| x % p != 0) {
            out.push(m)
        }
    }
    out
}
