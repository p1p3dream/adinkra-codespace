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
fn elim(mut vs: Vec<R>, base: &mut M<u32, R>) -> Vec<R> {
    let mut ans = vec![];
    vs.reverse();
    for mut x in vs {
        while let Some((&j, &v)) = x.first_key_value() {
            if let Some(b) = base.get(&j) {
                let g = b[&j];
                for a in x.values_mut() {
                    *a *= g
                }
                for (&k, &f) in b {
                    put(&mut x, k, -v * f)
                }
                let d = x.values().fold(0, |a, &b| gcd(a, b));
                for a in x.values_mut() {
                    *a /= d
                }
            } else {
                base.insert(j, x.clone());
                break;
            }
        }
        if x.is_empty() {
            ans.push(x)
        }
    }
    ans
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
fn orbit(d: u32, sets: &[u32]) -> Vec<R> {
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
    let mut bas = M::<u32, (R, R)>::new();
    let mut ans = vec![];
    for mut v in orbits {
        let mut r = raise(&v, 0);
        while let Some((&j, &a)) = r.first_key_value() {
            if let Some((b, t)) = bas.get(&j) {
                let c = b[&j];
                for k in r.values_mut().chain(v.values_mut()) {
                    *k *= c
                }
                for (&h, &k) in b {
                    put(&mut r, h, -a * k)
                }
                for (&h, &k) in t {
                    put(&mut v, h, -a * k)
                }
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
            for j in 0..4 {
                assert!(raise(&v, j).is_empty())
            }
            ans.push(v)
        }
    }
    ans
}
fn main() {
    let mut base = M::new();
    let mut total = 0;
    for is_high in [false, true] {
        let modes = (0u32..32)
            .filter(|x| x.count_ones() <= 3 && (!is_high || x.count_ones() != 3 || x & 16 != 0))
            .collect::<Vec<_>>();
        let mut halves = [M::new(), M::new()];
        for (h, part) in modes.chunks(modes.len() / 2).enumerate() {
            for v in 0..(1usize << part.len()) {
                let mut a = [0i32; 5];
                let mut m = 0u32;
                for (i, &b) in part.iter().enumerate() {
                    if v >> i & 1 != 0 {
                        m |= 1 << b;
                        for j in 0..5 {
                            a[j] += 2 * ((b >> j) & 1) as i32 - 1;
                        }
                    }
                }
                halves[h].entry(a).or_insert_with(Vec::new).push(m);
            }
        }
        let mut sets = M::new();
        let tg = if is_high {
            [-5, -5, -5, -5, -3]
        } else {
            [-4; 5]
        };
        for (w, l) in &halves[0] {
            if let Some(rr) = halves[1].get(&std::array::from_fn(|i| tg[i] - w[i])) {
                for &a in l {
                    for &b in rr {
                        let word = a | b | if is_high { 1 << 15 } else { 0 };
                        sets.entry(word.count_ones())
                            .or_insert_with(Vec::new)
                            .push(word);
                    }
                }
            }
        }
        for (d, v) in sets {
            let orbits = orbit(d, &v);
            let mut cols = vec![];
            for mut c in orbits.iter().cloned() {
                for _ in 0..5 {
                    c = raise(&c, 4);
                }
                cols.push(c);
            }
            let free = elim(cols, &mut base).len();
            total += free;
            println!(
                "high {is_high} d {d} wt {} GL {} gain {free}",
                v.len(),
                orbits.len()
            );
        }
    }
    println!("upper {total}");
}
