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
    let mut sets = M::new();
    for (w, l) in &halves[0] {
        if let Some(next) = halves[1].get(&w.map(|x| -4 - x)) {
            for &a in l {
                for &b in next {
                    sets.entry((a | b).count_ones())
                        .or_insert_with(Vec::new)
                        .push(a | b);
                }
            }
        }
    }
    let mut base = M::new();
    let mut all = 0;
    for (&d, set) in sets.iter().rev() {
        let v = orbit(d, set);
        let mut vs = vec![];
        let mut raw = 0;
        for x in &v {
            let mut z = x.clone();
            let mut y = x.clone();
            for _ in 0..5 {
                z = raise(&z, 4);
                y = raise(&y, 4);
            }
            if y.is_empty() {
                raw += 1
            }
            vs.push(z);
        }
        let init = base.len();
        let n = elim(vs, &mut base).len();
        all += n;
        println!(
            "d={d} wt={} GL={} uncombined={raw} extend={n} loss={}",
            set.len(),
            v.len(),
            base.len() - init
        );
    }
    println!("total {all}");
}
