// Spin(10) half-spin exterior highest lines and the five lowest probes.
fn dim(w: [i64; 5]) -> i128 {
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
type R = M<usize, i64>;
const P: i64 = 1000000007;
fn inc(r: &mut R, i: usize, f: i64) {
    let a = r.entry(i).or_default();
    *a = (*a + f) % P;
    if *a == 0 {
        r.remove(&i);
    }
}
fn sg(k: usize) -> i64 {
    1 - 2 * (k.count_ones() as i64 % 2)
}
fn act(m: usize, a: usize) -> Option<(usize, i64)> {
    let ann = a.count_ones() % 2 == 0;
    let pos = if ann { 31 ^ a } else { a };
    let bit = 1 << (pos / 2);
    if (m & bit != 0) != ann {
        return None;
    }
    Some((
        m ^ bit,
        sg(m & (bit - 1)) * if ann { sg(pos & 21) } else { 1 },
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
type K = [u8; 5];
type Cov = M<K, i64>;
fn add<T: Ord + Copy>(r: &mut M<T, i64>, i: T, u: i64) {
    let x = r.entry(i).or_default();
    *x = (*x + u) % P;
    if *x == 0 {
        r.remove(&i);
    }
}
fn power(mut x: i64, mut y: i64) -> i64 {
    let mut z = 1;
    while y > 0 {
        if y % 2 == 1 {
            z = z * x % P
        }
        x = x * x % P;
        y /= 2;
    }
    z
}
fn bump(t: &Cov, j: u8, quartic: bool) -> Cov {
    let mut r = M::new();
    for (&k, &a) in t {
        for i in usize::from(quartic)..5 {
            if i > 1 && k[i] == k[i - 1] {
                continue;
            }
            let mut l = k;
            if j == 5 {
                if l[i] & 16 != 0 {
                    continue;
                }
                l[i] += 16
            } else if j == 4 {
                if l[i] & 24 != 0 {
                    continue;
                }
                l[i] += 24
            } else {
                if (l[i] >> j) & 3 != 2 {
                    continue;
                }
                l[i] ^= 3 << j
            }
            let n = if i == 0 {
                1
            } else {
                l[1..].iter().filter(|&&x| x == l[i]).count() as i64
            };
            l[1..].sort();
            add(&mut r, l, n * a)
        }
    }
    r
}
fn insert(base: &mut M<K, (Cov, R)>, mut r: Cov, mut v: R) -> bool {
    while let Some((&i, &x)) = r.last_key_value() {
        if let Some((t, w)) = base.get(&i) {
            for (&l, &y) in t {
                add(&mut r, l, -x * y)
            }
            for (&k, &y) in w {
                inc(&mut v, k, -x * y)
            }
        } else {
            let u = power(x, P - 2);
            for e in r.values_mut().chain(v.values_mut()) {
                *e = *e * u % P
            }
            base.insert(i, (r, v));
            return true;
        }
    }
    false
}
fn filter(t: &Cov) -> bool {
    t.keys()
        .next()
        .map(|k| k[1..].iter().map(|x| (x & 15).count_ones()).sum::<u32>() <= 4)
        .unwrap_or(false)
}
fn quartic() -> (M<K, (Cov, R)>, Vec<Vec<usize>>) {
    let mut b = M::new();
    let mut words = vec![];
    let mut q = std::collections::VecDeque::new();
    for h in (0..5).rev() {
        let k = std::array::from_fn(|j| if j + h >= 5 { 16 } else { 0 });
        q.push_back((M::from([(k, 1)]), vec![h]));
    }
    while let Some((t, w)) = q.pop_front() {
        if !insert(&mut b, t.clone(), R::from([(words.len(), 1)])) {
            continue;
        }
        for j in (0..5).rev() {
            let v = bump(&t, j, true);
            if filter(&v) {
                let mut x = w.clone();
                x.push(j as usize);
                q.push_back((v, x));
            }
        }
        words.push(w);
    }
    println!("quartic {}", words.len());
    (b, words)
}
type Stencil = M<(usize, usize), i64>;
fn convert(z: &Cov, b: &M<K, (Cov, R)>) -> Stencil {
    let mut expr = M::new();
    for i in 0..32 {
        let mut r: Cov = z
            .iter()
            .filter(|(k, _)| k[0] == i)
            .map(|(&k, &x)| ([0, k[1], k[2], k[3], k[4]], x))
            .collect();
        while let Some((&k, &x)) = r.last_key_value() {
            let (t, w) = b.get(&k).expect("not Cartan");
            for (&l, &a) in t {
                add(&mut r, l, -x * a)
            }
            for (&n, &a) in w {
                add(&mut expr, (i as usize, n), x * a)
            }
        }
    }
    expr
}

fn jc(b: &M<K, (Cov, R)>, w: &[Vec<usize>]) -> Vec<Stencil> {
    let mut seed = Cov::new();
    for idx in 0..2 {
        for line in std::fs::read_to_string(format!("row4224_{idx}.tsv"))
            .unwrap()
            .lines()
        {
            let a = line
                .split_whitespace()
                .map(|s| s.parse::<i64>().unwrap())
                .collect::<Vec<_>>();
            let mut k: K = std::array::from_fn(|i| 31 - a[i] as u8);
            k[1..].sort();
            let u = k.iter().map(|&z| sg(z as usize & 21)).product::<i64>();
            add(&mut seed, k, u * (1 + 7 * idx as i64) * a[5] as i64);
        }
    }
    let mut q = std::collections::VecDeque::from([(seed, 0usize)]);
    let mut full = M::new();
    let mut candidates = vec![];
    let mut pos = M::new();
    while let Some((t, k)) = q.pop_front() {
        if !insert(&mut full, t.clone(), M::new()) {
            continue;
        }
        for j in [5, 3, 2, 1, 0] {
            let d = k + usize::from(j == 3);
            if d == 0 {
                q.push_back((lift(&t, j, false), d));
            }
        }
        for j in (0..5).rev() {
            if k + usize::from(j >= 3) == 0 {
                insert(&mut pos, bump(&t, j, false), R::new());
            }
        }
        candidates.push(t);
    }
    let mut ops = vec![];
    println!("output {} raises {}", full.len(), pos.len());
    for t in &candidates {
        if insert(&mut pos, t.clone(), R::new()) {
            let s = convert(t, &b);
            exact(t, &s, &w);
            println!("constraint: {} components, {} word terms", t.len(), s.len());
            ops.push(s);
        }
    }
    assert_eq!((full.len(), ops.len()), (4, 4));
    ops
}
fn j137(b: &M<K, (Cov, R)>, w: &[Vec<usize>]) -> Vec<Stencil> {
    let mut seed = Cov::new();
    for l in include_str!("j137_points.tsv").lines() {
        let v: Vec<i64> = l.split_whitespace().map(|n| n.parse().unwrap()).collect();
        let k = std::array::from_fn(|j| v[j] as u8);
        seed.insert(k, v[5]);
    }
    let mut q = std::collections::VecDeque::from([(seed, 0usize)]);
    let mut full = M::new();
    let mut candidates = vec![];
    let mut pos = M::new();
    while let Some((t, k)) = q.pop_front() {
        if !insert(&mut full, t.clone(), M::new()) {
            continue;
        }
        for j in [5, 3, 2, 1, 0] {
            let d = k + usize::from(j == 3);
            if d <= 1 {
                q.push_back((lift(&t, j, false), d));
            }
        }
        for j in (0..5).rev() {
            if k + usize::from(j >= 3) <= 1 {
                insert(&mut pos, bump(&t, j, false), R::new());
            }
        }
        candidates.push(t);
    }
    let mut ops = vec![];
    println!("output {} raises {}", full.len(), pos.len());
    for t in &candidates {
        if insert(&mut pos, t.clone(), R::new()) {
            let s = convert(t, &b);
            exact(t, &s, &w);
            println!("constraint: {} components, {} word terms", t.len(), s.len());
            ops.push(s);
        }
    }
    assert_eq!(ops.len(), 8);
    ops
}
fn system() -> (Vec<Stencil>, Vec<Vec<usize>>) {
    let (b, w) = quartic();
    let mut a = jc(&b, &w);
    a.extend(j137(&b, &w));
    assert_eq!(a.len(), 12);
    (a, w)
}
fn ker(rows: M<(usize, usize, usize), R>, n: usize, cost: &mut usize) -> Vec<R> {
    let mut b = M::<usize, R>::new();
    let mut rows = rows.into_values().collect::<Vec<_>>();
    rows.sort_by_key(|x| x.len());
    for mut r in rows {
        while let Some((&i, &x)) = r.last_key_value() {
            if let Some(t) = b.get(&i) {
                *cost += t.len();
                assert!(*cost < 15000000);
                for (&l, &y) in t {
                    inc(&mut r, l, -x * y)
                }
            } else {
                let a = power(x, P - 2);
                for z in r.values_mut() {
                    *z = *z * a % P
                }
                b.insert(i, r);
                break;
            }
        }
    }
    let mut ans = vec![];
    for j in 0..n {
        if b.contains_key(&j) {
            continue;
        }
        let mut v = R::from([(j, 1)]);
        for (&k, t) in b.iter() {
            let x = t
                .iter()
                .map(|(i, u)| u * v.get(i).copied().unwrap_or(0) % P)
                .sum::<i64>()
                % P;
            if x != 0 {
                v.insert(k, -x);
            }
        }
        ans.push(v);
    }
    ans
}
fn main() {
    audit();
    let (ops, words) = system();
    let mut mult = 0;
    let mut gen = 0;
    let mut cost = 0;
    let even = (0usize..32)
        .filter(|x| x.count_ones() % 2 == 1)
        .collect::<Vec<_>>();
    let mut tabs = M::<[i64; 5], Vec<(usize, usize)>>::new();
    for m in 0..65536usize {
        let wt: [i64; 5] = std::array::from_fn(|i| {
            even.iter()
                .filter(|&&k| m >> (k / 2) & 1 != 0)
                .map(|a| if a >> i & 1 == 1 { 1 } else { -1 })
                .sum()
        });
        for h in (0..5).rev() {
            let mut u = wt.map(|x| x + 4);
            u[4] -= 2 * h as i64;
            if u[..4].windows(2).all(|w| w[0] >= w[1]) && u[3] >= u[4].abs() {
                tabs.entry(u).or_default().push((h, m));
            }
        }
    }
    let mut tot = 0;
    let mut var = 0;
    println!("weights={}", tabs.len());
    for (u, vs) in tabs {
        let n = vs.len();
        var += n;
        let mut eq = M::<(usize, usize, usize), R>::new();
        for (i, &(h, m)) in vs.iter().enumerate() {
            for j in (0..5).rev() {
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
            for bit in 0..2 {
                if let Some((t, f)) = act(m, bit * 16) {
                    inc(eq.entry((5, h + bit, t)).or_default(), i, f);
                }
            }
        }
        let z = ker(eq, n, &mut cost);
        mult += z.len();
        gen += z.len() as i128 * dim(u);
        let mut test = M::new();
        for (col, t) in z.iter().enumerate() {
            let mut vs0: [R; 5] = std::array::from_fn(|_| R::new());
            for (&i, &k) in t {
                let (h, m) = vs[i];
                vs0[h].insert(m, k);
            }
            let mut cache = M::new();
            for (l, op) in ops.iter().enumerate() {
                for (&(a, j), &c) in op {
                    let vector = cache.entry(j).or_insert_with(|| {
                        let word = &words[j];
                        let mut y = vs0[word[0]].clone();
                        for &r in &word[1..] {
                            y = raise(y, r, &even);
                        }
                        y
                    });
                    for (&m, &y) in vector.iter() {
                        if let Some((b, f)) = act(m, a) {
                            inc(test.entry((l, 0, b)).or_default(), col, c * f * y);
                        }
                    }
                }
            }
        }
        let c = ker(
            test.iter()
                .filter(|(k, _)| k.0 < 4)
                .map(|(k, v)| (*k, v.clone()))
                .collect(),
            z.len(),
            &mut cost,
        )
        .len();
        let t = ker(
            test.iter()
                .filter(|(k, _)| k.0 >= 4)
                .map(|(k, v)| (*k, v.clone()))
                .collect(),
            z.len(),
            &mut cost,
        )
        .len();
        let k = ker(test, z.len(), &mut cost).len();
        println!("caps {u:?} {c} {t} {k}");
        if k > 0 {
            tot += k as i128 * dim(u);
            println!("{u:?} upper={k}/{}", z.len());
        }
    }
    println!("vars {var}, cost {cost} main dim {gen} multiplicities {mult}, upper kernel {tot}");
    assert_eq!(gen, 3793i128 * 65536 - 2);
    assert!(tot <= gen);
}
// Rebuild symmetric-power actions over the integers, including all equal slots.
fn lift(t: &Cov, j: u8, quartic: bool) -> Cov {
    let mut r = Cov::new();
    for (&k, &a) in t {
        for i in usize::from(quartic)..5 {
            if i > 1 && k[i] == k[i - 1] {
                continue;
            }
            let mut l = k;
            match j {
                5 if l[i] < 16 => l[i] += 16,
                4 if l[i] & 24 == 0 => l[i] += 24,
                0..=3 if (l[i] >> j) & 3 == 2 => l[i] ^= 3 << j,
                _ => continue,
            }
            let copies = if i == 0 {
                1
            } else {
                l[1..].iter().filter(|&&c| c == l[i]).count() as i64
            };
            l[1..].sort();
            *r.entry(l).or_default() += copies * a;
        }
    }
    r.retain(|_, a| *a != 0);
    r
}
fn exact(t: &Cov, s: &Stencil, w: &[Vec<usize>]) {
    let mut f = M::<K, i128>::new();
    let den = 1_451_520i128 * 128 * 81;
    assert_ne!(den % P as i128, 0);
    for (&(a, j), &x) in s {
        let mut y = x.rem_euclid(P);
        let mut n = P;
        let mut u = 1;
        let mut v = 0;
        while y > 22000 {
            let q = n / y;
            (n, y) = (y, n - q * y);
            (v, u) = (u, v - q * u);
        }
        assert_eq!(den % u as i128, 0, "{y} {u}");
        let h = w[j][0];
        let k = std::array::from_fn(|i| if i + h >= 5 { 16 } else { 0 });
        let mut r = Cov::from([(k, 1)]);
        for &root in &w[j][1..] {
            r = lift(&r, root as u8, true);
        }
        for (mut z, d) in r {
            z[0] = a as u8;
            *f.entry(z).or_default() += d as i128 * y as i128 * (den / u as i128);
        }
    }
    for (&k, &a) in t {
        *f.entry(k).or_default() -= den * a as i128;
    }
    assert!(f.values().all(|&x| x == 0));
}
fn audit() {
    let even = (0usize..32)
        .filter(|i| i.count_ones() % 2 == 1)
        .collect::<Vec<_>>();
    let mut count = 0;
    for m in [0, 1, 0x3569, 0x3cfa, 0xffff] {
        for a in 0..32usize {
            for b in 0..32usize {
                let mut r = R::new();
                for (i, j) in [(a, b), (b, a)] {
                    if let Some((x, s)) = act(m, i) {
                        if let Some((y, t)) = act(x, j) {
                            inc(&mut r, y, s * t)
                        }
                    }
                }
                if a + b == 31 {
                    inc(
                        &mut r,
                        m,
                        -sg((if a.count_ones() % 2 == 1 { a } else { b }) & 21),
                    )
                }
                assert!(r.is_empty());
                count += 1;
            }
            for j in 0..5 {
                let mut v = if let Some((x, t)) = act(m, a) {
                    raise(R::from([(x, t)]), j, &even)
                } else {
                    R::new()
                };
                for (k, s) in raise(R::from([(m, 1)]), j, &even) {
                    if let Some((l, t)) = act(k, a) {
                        inc(&mut v, l, -s * t);
                    }
                }
                let x = if j == 4 {
                    if a & 24 == 0 {
                        Some(a + 24)
                    } else {
                        None
                    }
                } else if a >> j & 3 == 2 {
                    Some(a ^ (3 << j))
                } else {
                    None
                };
                if let Some((l, t)) = x.and_then(|b| act(m, b)) {
                    inc(&mut v, l, -t)
                }
                assert!(v.is_empty());
                count += 1;
            }
        }
    }
    println!("odd polarization: {count} CAR and covariance controls");
}
