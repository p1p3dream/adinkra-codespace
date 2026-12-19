use std::collections::{BTreeMap as M, BTreeSet as S};
type R = M<u32, i128>;
fn s(a: u32) -> i128 {
    1 - 2 * (a.count_ones() % 2) as i128
}
fn put(r: &mut R, j: u32, a: i128) {
    let x = r.entry(j).or_default();
    *x += a;
    if *x == 0 {
        r.remove(&j);
    }
}
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn trans(m: u32, j: u32, d: u32) -> (u32, i128) {
    let mut a = 0u32;
    let mut f = if (d / 2 - 2) % 2 == 0 { 1 } else { -1 };
    for u in 0..32 {
        if m >> u & 1 == 0 {
            continue;
        }
        let c = (u >> j) & 3;
        let b = if c == 1 || c == 2 { u ^ (3 << j) } else { u };
        if c == 3 {
            f = -f
        }
        f *= s(a & (!0u32 << b));
        a |= 1 << b;
    }
    (a, f)
}
fn raise(v: &R, j: u32) -> R {
    let mut r = R::new();
    for (&m, &f) in v {
        for i in 0..32 {
            if m >> i & 1 == 0 {
                continue;
            }
            let b = if j == 4 {
                if i & 16 != 0 {
                    continue;
                }
                i + 16
            } else {
                if i >> j & 3 != 2 {
                    continue;
                }
                i ^ (3 << j)
            };
            if m >> b & 1 != 0 {
                continue;
            }
            let a = m ^ (1 << i);
            put(
                &mut r,
                a ^ (1 << b),
                f * s(a & ((1 << i) - 1)) * s(a & ((1 << b) - 1)),
            )
        }
    }
    r
}
fn diff(v: &R, j: u32) -> R {
    let mut r = R::new();
    for (&m, &f) in v {
        for i in 0..32 {
            if m >> i & 1 == 0 || i >> j & 3 != 1 {
                continue;
            }
            let b = i ^ (3 << j);
            if m >> b & 1 != 0 {
                continue;
            }
            let a = m ^ (1 << i);
            put(
                &mut r,
                a ^ (1 << b),
                f * s(a & ((1 << i) - 1)) * s(a & ((1 << b) - 1)),
            )
        }
    }
    r
}
fn ax(r: &mut R, v: &R, n: i128) {
    for (&i, &a) in v {
        put(r, i, n * a)
    }
}
fn null<K: Ord + Copy>(vs: Vec<R>, test: impl Fn(&R) -> M<K, i128>) -> Vec<R> {
    let mut bas = M::<K, (M<K, i128>, R)>::new();
    let mut ans = vec![];
    for mut v in vs {
        let mut r = test(&v);
        while let Some((&j, &a)) = r.first_key_value() {
            if let Some((b, t)) = bas.get(&j) {
                let c = b[&j];
                for k in r.values_mut().chain(v.values_mut()) {
                    *k *= c
                }
                for (&h, &k) in b {
                    let e = r.entry(h).or_default();
                    *e -= a * k;
                    if *e == 0 {
                        r.remove(&h);
                    }
                }
                ax(&mut v, t, -a);
                let g = v.values().chain(r.values()).fold(0, |a, &x| gcd(a, x));
                for k in v.values_mut().chain(r.values_mut()) {
                    *k /= g
                }
            } else {
                bas.insert(j, (r.clone(), v.clone()));
                break;
            }
        }
        if r.is_empty() {
            ans.push(v)
        }
    }
    ans
}
fn orbit(d: u32, sets: &[u32], p: usize) -> Vec<R> {
    let mut seen = S::new();
    let mut orbits = vec![];
    for &m in sets {
        if seen.contains(&m) {
            continue;
        }
        let mut q = vec![(m, 1)];
        let mut r = R::new();
        let mut ok = true;
        while let Some((a, f)) = q.pop() {
            if seen.insert(a) {
                r.insert(a, f);
                for j in 0..4 {
                    if p == 1 && j == 0 || p == 2 && j == 3 {
                        continue;
                    }
                    let (b, g) = trans(a, j, d);
                    q.push((b, f * g))
                }
            } else {
                ok &= r[&a] == f
            }
        }
        if ok {
            orbits.push(r)
        }
    }
    let mut z = orbits;
    for j in (0..4).rev() {
        z = null(z, |v| raise(v, j));
    }
    z
}
fn forced(v: &R, p: usize) -> R {
    let mut r = R::new();
    for i in [0u32, 1, 2, 4, 8, 16] {
        let (a, t) = if p == 0 {
            (i, s(i))
        } else {
            let j = 1 << ((p - 1) % 5);
            if (i & j == 0) != (p <= 5) {
                continue;
            }
            (i ^ j, s(i & (j - 1)))
        };
        let b = 31 - i;
        for (&m, &f) in v {
            if m >> a & 1 == 0 {
                let z = m | (1 << a);
                put(
                    &mut r,
                    z | (1 << b),
                    f * t * s(i & 21) * s(m & ((1 << a) - 1)) * s(z & ((1 << b) - 1)),
                )
            }
        }
    }
    r
}
fn test(v: &[R]) -> M<(usize, u32), i128> {
    let mut out = M::new();
    for p in 0..11 {
        let mut x = v[p].clone();
        for j in 1..=5 {
            x = raise(&x, 4);
            if j == 1 && p == 0 {
                ax(&mut x, &v[5], -10)
            }
            if j == 1 && p == 10 {
                ax(&mut x, &v[0], 5)
            }
            if j == 2 && p == 10 {
                ax(&mut x, &v[5], -20)
            }
        }
        for (k, f) in x {
            out.insert((p, k), f);
        }
    }
    out
}
fn main() {
    let low = (0u32..32)
        .filter(|x| x.count_ones() <= 3)
        .collect::<Vec<_>>();
    let mut halves = [M::new(), M::new()];
    for h in 0..2 {
        for i in 0..8192 {
            let mut w = [0i32; 5];
            let mut m = 0u32;
            for j in 0..13 {
                if i >> j & 1 != 0 {
                    let b = low[j + 13 * h];
                    m |= 1 << b;
                    for k in 0..5 {
                        w[k] += ((b >> k) & 1) as i32 * 2 - 1
                    }
                }
            }
            halves[h].entry(w).or_insert_with(Vec::new).push(m);
        }
    }
    let get = |d: u32, p: usize| {
        let mut sets = vec![];
        for (w, l) in &halves[0] {
            let mut u = w.map(|x| -4 - x);
            if p == 1 {
                u[0] += 2
            }
            if p == 2 {
                u[4] -= 2
            }
            if let Some(next) = halves[1].get(&u) {
                for &a in l {
                    for &b in next {
                        if (a | b).count_ones() == d {
                            sets.push(a | b)
                        }
                    }
                }
            }
        }
        orbit(d, &sets, p)
    };
    for d in [26, 24, 22, 20, 18, 16, 14, 10, 8, 6] {
        println!("new d={d}");
        let z = null(get(d, 0), |r| {
            let mut y = r.clone();
            for _ in 0..5 {
                y = raise(&y, 4)
            }
            y
        });
        println!("leading scalar count {}", z.len());
        let mut cols = vec![];
        for j in 0..3 {
            let basis = get(d + 2, j);
            println!("p={j} multiplicity {}", basis.len());
            for b in basis {
                let mut v = vec![R::new(); 11];
                match j {
                    0 => v[0] = b,
                    1 => {
                        v[1] = b;
                        for j in 0..4 {
                            v[j + 2] = diff(&v[j + 1], j as u32)
                        }
                    }
                    _ => {
                        v[10] = b;
                        for j in (0..4).rev() {
                            v[j + 6] = diff(&v[j + 7], j as u32);
                            for f in v[j + 6].values_mut() {
                                *f = -*f
                            }
                        }
                    }
                }
                cols.push(test(&v));
            }
        }
        let n = cols.len();
        for (i, v) in z.iter().enumerate() {
            let vv = (0..11).map(|p| forced(v, p)).collect::<Vec<_>>();
            let x = test(&vv);
            println!("rhs {i} entries {}", x.len());
            cols.push(x)
        }
        let kern = null(
            (0..cols.len() as u32).map(|i| R::from([(i, 1)])).collect(),
            |v| cols[*v.keys().next().unwrap() as usize].clone(),
        );
        let r = kern
            .iter()
            .filter(|v| *v.keys().last().unwrap() >= n as u32)
            .count();
        println!("columns {} kernel {} extend {r}", cols.len(), kern.len());
    }
}
