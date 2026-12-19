// Joint first jet at theta 14 with one four-bit letter allowed.
// Variables u=0 scalar, 1 parity, 2..6 creation, 7..11 annihilation.
use std::collections::{BTreeMap as M, BTreeSet as Set};
type T = (u8, u32);
type V = M<T, i64>;
type R = M<usize, i64>;
const P: i64 = 65521;
fn sign(k: u32) -> i64 {
    if k % 2 == 1 {
        -1
    } else {
        1
    }
}
fn put<K: Ord + Copy>(v: &mut M<K, i64>, i: K, f: i64) {
    let e = v.entry(i).or_default();
    *e = (*e + f) % P;
    if *e == 0 {
        v.remove(&i);
    }
}
fn wedge(m: u32, i: u32) -> (u32, i64) {
    if m >> i & 1 != 0 {
        return (m, 0);
    }
    (m | 1 << i, sign(((m as u64) >> (i + 1)).count_ones()))
}
fn perm((p, m): T, j: u32) -> (T, i64) {
    let mut f = if p == 0 { -1 } else { 1 };
    let mut n = 0;
    for i in 0u32..32 {
        if m >> i & 1 == 0 {
            continue;
        }
        let z = match (i >> j) & 3 {
            0 => i,
            3 => {
                f = -f;
                i
            }
            _ => i ^ (3 << j),
        };
        let (a, b) = wedge(n, z);
        n = a;
        f *= b;
    }
    let q = if p < 2 {
        p
    } else {
        let z = (p - 2) % 5;
        if z == j as u8 {
            p + 1
        } else if z == j as u8 + 1 {
            p - 1
        } else {
            p
        }
    };
    ((q, n), f)
}
fn raise(v: &V, short: bool, mutant: bool) -> V {
    let mut out = V::new();
    for (&(p, m), &f) in v {
        for i in 0u32..32 {
            if m >> i & 1 == 0 {
                continue;
            }
            let a = if short {
                if i & 16 != 0 {
                    continue;
                }
                i | 16
            } else {
                if i & 3 != 2 {
                    continue;
                }
                i ^ 3
            };
            let (x, k) = wedge(m ^ (1 << i), a);
            if k != 0 {
                put(
                    &mut out,
                    (p, x),
                    k * f * sign(((m as u64) >> (i + 1)).count_ones()),
                )
            }
        }
        // contragredient of [short raise, Clifford vector] or replacement 2->1.
        match (short, p) {
            (true, 6) => put(&mut out, (1, m), if mutant { 2 * f } else { -2 * f }),
            (true, 1) => put(&mut out, (11, m), f),
            (false, 2) => put(&mut out, (3, m), -f),
            (false, 8) => put(&mut out, (7, m), f),
            _ => {}
        }
    }
    out
}
fn complete(v: &V) -> V {
    let mut out = v.clone();
    for (&(p, m), &f) in v {
        if p != 0 {
            continue;
        }
        for i in [0u32, 1, 2, 4, 8, 16] {
            let mut terms = vec![(1, i, sign(i.count_ones()))];
            for j in 0u32..5 {
                let arrow = if i >> j & 1 == 0 { 2 } else { 7 };
                terms.push((
                    arrow + j as u8,
                    i ^ (1 << j),
                    sign((i & ((1 << j) - 1)).count_ones()),
                ));
            }
            let b = 31 - i;
            let d = i.count_ones();
            let swaps = (0..5)
                .filter(|&j| i >> j & 1 != 0)
                .map(|j| (b & ((1u32 << j) - 1)).count_ones())
                .sum::<u32>();
            for (q, j, g) in terms {
                let (x, a) = wedge(m, j);
                let (y, c) = wedge(x, b);
                if a * c != 0 {
                    put(
                        &mut out,
                        (q, y),
                        f * a * c * g * sign(d * (d + 1) / 2 + swaps),
                    );
                }
            }
        }
    }
    out
}
fn monomials() -> Set<T> {
    let modes = (0u32..32)
        .filter(|x| x.count_ones() < 4)
        .rev()
        .collect::<Vec<_>>();
    let mut pairs = [M::new(), M::new()];
    for h in 0..2 {
        for x in 0u32..8192 {
            let mut count = [0i8; 5];
            let mut m = 0;
            for i in 0..13 {
                if x >> i & 1 == 0 {
                    continue;
                }
                let j = modes[13 * h + i];
                m |= 1u32 << j;
                for k in 0..5 {
                    count[k] += ((j >> k) & 1) as i8;
                }
            }
            pairs[h]
                .entry((count, x.count_ones()))
                .or_insert_with(Vec::new)
                .push(m);
        }
    }
    let mut out = Set::new();
    for p in 0..12u8 {
        let d = if p == 0 { 14 } else { 16 };
        let mut u = [(d / 2 - 2) as i8; 5];
        if p > 1 {
            u[((p - 2) % 5) as usize] += if p >= 7 { -1 } else { 1 }
        }
        for high in [0u32, 1 << 30, 1 << 29, 1 << 27, 1 << 23, 1 << 15] {
            let mut u = u;
            let mut d = d;
            if high != 0 {
                d -= 1;
                for k in 0..5 {
                    u[k] -= ((high.trailing_zeros() >> k) & 1) as i8;
                }
            }
            for (&(w, n), xs) in &pairs[0] {
                if n > d {
                    continue;
                }
                if let Some(ys) = pairs[1].get(&(std::array::from_fn(|i| u[i] - w[i]), d - n)) {
                    for &a in xs {
                        for &b in ys {
                            out.insert((p, a | b | high));
                        }
                    }
                }
            }
        }
    }
    out
}
fn kernel(cols: Vec<R>) -> Vec<R> {
    let mut piv = M::<usize, (R, R)>::new();
    let mut ans = vec![];
    for (j, mut v) in cols.into_iter().enumerate() {
        let mut r = R::from([(j, 1)]);
        while let Some((&i, &f)) = v.first_key_value() {
            if let Some((a, b)) = piv.get(&i) {
                let d = a[&i];
                for x in v.values_mut().chain(r.values_mut()) {
                    *x = *x * d % P
                }
                for (&k, &x) in a {
                    put(&mut v, k, -x * f)
                }
                for (&k, &x) in b {
                    put(&mut r, k, -x * f)
                }
            } else {
                piv.insert(i, (v.clone(), r.clone()));
                break;
            }
        }
        if v.is_empty() {
            ans.push(r)
        }
    }
    ans
}
fn ker(vs: &[V], f: impl Fn(&V) -> V) -> Vec<V> {
    let mut rows = M::new();
    let cols = vs
        .iter()
        .map(|v| {
            f(v).into_iter()
                .map(|(i, a)| {
                    let n = rows.len();
                    (*rows.entry(i).or_insert(n), a)
                })
                .collect()
        })
        .collect();
    kernel(cols)
        .iter()
        .map(|r| {
            let mut v = V::new();
            for (&j, &x) in r {
                for (&k, &a) in &vs[j] {
                    put(&mut v, k, a * x)
                }
            }
            v
        })
        .collect()
}
// Read the ordered products directly, without invoking conjugation.
fn apply(v: &V, i: u32) -> V {
    let mut ans = V::new();
    for (&(p, m), &x) in v {
        let b = 31 - i;
        if m >> b & 1 != 0 {
            put(
                &mut ans,
                (p, m ^ (1 << b)),
                x * sign((i & 21).count_ones() + ((m as u64) >> (b + 1)).count_ones()),
            );
        }
        if p != 0 {
            continue;
        }
        for a in 1..=11u8 {
            let (j, s) = if a == 1 {
                (i, sign(i.count_ones()))
            } else {
                let k = 1u32 << ((a - 2) % 5);
                if (a >= 7) != (i & k != 0) {
                    continue;
                }
                (i ^ k, sign((i & (k - 1)).count_ones()))
            };
            let (n, f) = wedge(m, j);
            put(&mut ans, (a, n), -x * f * s);
        }
    }
    ans
}
fn ok(v: &V) -> bool {
    if !apply(v, 0).is_empty() {
        return false;
    }
    for j in 0..5 {
        let t = apply(v, 1 << j);
        for i in 0..j {
            if !apply(&t, 1 << i).is_empty() {
                return false;
            }
        }
    }
    true
}
fn main() {
    let mut keys = monomials();
    let mut cols = vec![];
    while let Some(&i) = keys.last() {
        let mut stack = vec![(i, 1)];
        let mut v = V::new();
        let mut valid = true;
        while let Some((u, a)) = stack.pop() {
            if keys.remove(&u) {
                v.insert(u, a);
                for j in (0..4).rev() {
                    let (w, b) = perm(u, j);
                    stack.push((w, b * a));
                }
            } else {
                valid &= v[&u] == a;
            }
        }
        if valid {
            cols.push(v)
        }
    }
    let g = ker(&cols, |x| raise(x, false, false));
    let mut out = vec![];
    let mut neg = 0;
    let mut omit = 0;
    for v in &g {
        let u = complete(v);
        assert!(ok(&u));
        assert!(raise(&u, false, false).is_empty());
        if v.keys().any(|k| k.0 == 0) {
            let mut z = u.clone();
            for (&(p, _), a) in &mut z {
                if p != 0 {
                    *a = -*a
                }
            }
            neg += (!ok(&z)) as u32;
            let mut z = u.clone();
            z.retain(|&(_, m), _| {
                (m & 0x7fff_ffff).count_ones() == m.count_ones()
                    && [15, 23, 27, 29, 30]
                        .iter()
                        .filter(|&&a| m >> a & 1 == 1)
                        .count()
                        <= 1
            });
            omit += (!ok(&z)) as u32;
        }
        out.push(u)
    }
    assert!(neg > 0 && omit > 0);
    let sol = ker(&out, |v| {
        let mut z = v.clone();
        for _ in 0..5 {
            z = raise(&z, true, false);
        }
        z
    });
    let h = ker(&sol, |v| {
        v.iter()
            .filter(|(k, _)| k.0 == 0)
            .map(|(&k, &a)| (k, a))
            .collect()
    });
    assert_eq!((g.len(), sol.len(), h.len()), (59, 2, 1));
    println!("p={P} all {} columns checked directly. Nullity {}, pure correction {}, modular projection {}. Rejected negatives {neg}, omitted high terms {omit}",g.len(),sol.len(),h.len(),sol.len()-h.len());
}
