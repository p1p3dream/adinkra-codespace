// Horizontal corrections only at degree sixteen.
// Variables u=0 scalar, 1 parity, 2..6 creation, 7..11 annihilation.
use std::collections::{BTreeMap as M, BTreeSet as Set};
type T = (u8, u32);
type V = M<T, i64>;
type R = M<usize, i64>;
const P: i64 = 32003;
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
    for p in 1..12u8 {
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
        while let Some((&i, &f)) = v.last_key_value() {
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
fn main() {
    let mut keys = monomials();
    let mut orbits = vec![];
    println!("raw {}", keys.len());
    while let Some(&u) = keys.first() {
        let mut q = vec![(u, 1)];
        let mut orbit = V::new();
        let mut ok = true;
        while let Some((k, f)) = q.pop() {
            if keys.remove(&k) {
                orbit.insert(k, f);
                for j in 0..4 {
                    let (l, s) = perm(k, j);
                    q.push((l, s * f))
                }
            } else {
                ok &= orbit[&k] == f
            }
        }
        if ok {
            orbits.push(orbit)
        }
    }
    let gl = ker(&orbits, |v| raise(v, false, false));
    println!(
        "permutation orbits {}, GL multiplicity {}",
        orbits.len(),
        gl.len()
    );
    let xs = gl;
    for bad in [false] {
        let sol = ker(&xs, |v| {
            let mut r = v.clone();
            for _ in 0..5 {
                r = raise(&r, true, bad)
            }
            r
        });
        println!("V multiplicity upper {}", sol.len());
        assert_eq!(sol.len(), 1);
        let v = &sol[0];
        let (max, k) = (1..P)
            .map(|k| {
                (
                    v.values()
                        .map(|&b| ((b * k + P / 2).rem_euclid(P) - P / 2).abs())
                        .max()
                        .unwrap(),
                    k,
                )
            })
            .min()
            .unwrap();
        let t: V = v
            .iter()
            .map(|(&j, &b)| (j, (b * k + P / 2).rem_euclid(P) - P / 2))
            .collect();
        println!(
            "signed size {} max {} k {} first {:?}",
            t.len(),
            max,
            k,
            t.first_key_value()
        );
        assert!(max > 0);
        for (&(p, m), &a) in &t {
            assert!(p >= 1 && p <= 11 && m >> 31 == 0 && m.count_ones() == 16);
            assert!(
                [30, 29, 27, 23, 15]
                    .iter()
                    .filter(|&&i| m >> i & 1 == 1)
                    .count()
                    <= 1
            );
            for j in 0..5 {
                let wt: i32 = (0..32)
                    .filter(|i| m >> i & 1 == 1)
                    .map(|i| if i >> j & 1 == 1 { 1 } else { -1 })
                    .sum();
                assert_eq!(wt, -4 + 2 * ((p == 2 + j) as i32 - (p == 7 + j) as i32));
            }
            for j in 0..4 {
                let (u, b) = perm((p, m), j);
                assert_eq!(t[&u], a * b);
            }
        }
        assert!(integer(&t, false, false).is_empty());
        let fifth = |mut v: V, mutant| {
            for _ in 0..5 {
                v = integer(&v, true, mutant);
            }
            v
        };
        assert!(fifth(t.clone(), false).is_empty());
        assert!(!fifth(t.clone(), true).is_empty());
        let mut z = t.clone();
        z.pop_first();
        assert!(!fifth(z, false).is_empty());
        println!("integral substitution passed; dual sign and deletion rejected");
    }
}
fn integer(v: &V, short: bool, mutant: bool) -> V {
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
                add(
                    &mut out,
                    (p, x),
                    k * f * sign(((m as u64) >> (i + 1)).count_ones()),
                )
            }
        }
        // contragredient of [short raise, Clifford vector] or replacement 2->1.
        match (short, p) {
            (true, 6) => add(&mut out, (1, m), if mutant { 2 * f } else { -2 * f }),
            (true, 1) => add(&mut out, (11, m), f),
            (false, 2) => add(&mut out, (3, m), -f),
            (false, 8) => add(&mut out, (7, m), f),
            _ => {}
        }
    }
    out
}
fn add(r: &mut V, j: T, b: i64) {
    let a = r.entry(j).or_default();
    *a += b;
    if *a == 0 {
        r.remove(&j);
    }
}
