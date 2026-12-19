// In the presence of G, project the extra 4224 and 36960 rows onto their second anchors.
#[allow(dead_code)]
mod model {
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
    const P: i64 = 2147483647;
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
        while let Some((&i, &x)) = r.first_key_value() {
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
            .map(|k| k[1..].iter().map(|x| (x & 15).count_ones()).sum::<u32>() <= 7)
            .unwrap_or(false)
    }
    fn ker(rows: M<(usize, usize, usize), R>, n: usize, cost: &mut usize) -> Vec<R> {
        let mut b = M::<usize, R>::new();
        let mut rows = rows.into_values().collect::<Vec<_>>();
        rows.sort_by_key(|x| x.len());
        for mut r in rows {
            while let Some((&i, &x)) = r.first_key_value() {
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
            for (&k, t) in b.iter().rev() {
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
    type W = [i64; 5];
    fn wt(k: K) -> W {
        std::array::from_fn(|j| {
            k[2..]
                .iter()
                .map(|c| if c >> j & 1 == 1 { 1 } else { -1 })
                .sum()
        })
    }
    fn cubic_raise(f: &Cov, j: u8, up: bool) -> Cov {
        let mut r = Cov::new();
        for (&k, &x) in f {
            for i in 2..5 {
                if i > 2 && k[i] == k[i - 1] {
                    continue;
                }
                let mut t = k;
                if j == 4 {
                    if (k[i] & 24) != if up { 0 } else { 24 } {
                        continue;
                    }
                    t[i] ^= 24
                } else {
                    if k[i] >> j & 3 != if up { 2 } else { 1 } {
                        continue;
                    }
                    t[i] ^= 3 << j
                }
                let a = t[2..].iter().filter(|&&z| z == t[i]).count() as i64;
                t[2..].sort();
                *r.entry(t).or_default() += a * x;
            }
        }
        r.retain(|_, x| *x != 0);
        r
    }
    fn dom(u: W) -> bool {
        u[..4].windows(2).all(|z| z[0] >= z[1]) && u[3] >= u[4].abs()
    }
    fn basis() -> (Vec<Cov>, M<K, (Cov, R)>, Vec<Vec<usize>>) {
        let mut by = M::new();
        for i in 0..32 {
            for j in i..32 {
                for k in j..32 {
                    let t = [0, 0, i, j, k];
                    let w = wt(t);
                    if dom(w.map(|x| -x)) {
                        by.entry(w).or_insert(vec![]).push(t);
                    }
                }
            }
        }
        let mut low = vec![];
        let mut total = 0;
        for (w, keys) in by {
            let mut t = M::new();
            for (l, &k) in keys.iter().enumerate() {
                for i in 0..5 {
                    for (a, x) in cubic_raise(&Cov::from([(k, 1)]), i, false) {
                        let id = ((a[2] as usize) << 10) + ((a[3] as usize) << 5) + a[4] as usize;
                        inc(t.entry((i as usize, id, 0)).or_default(), l, x);
                    }
                }
            }
            for v in ker(t, keys.len(), &mut 0) {
                let mut f = Cov::new();
                for (i, x) in v {
                    let val = (x * 120 + P / 2).rem_euclid(P) - P / 2;
                    f.insert(keys[i], val);
                }
                for j in 0..5 {
                    assert!(cubic_raise(&f, j, false).is_empty());
                }
                println!("low {w:?} with {} slots", f.len());
                total += dim(w.map(|x| -x));
                low.push(f);
            }
        }
        assert_eq!(total, 5984);
        let mut b = M::new();
        let mut words = vec![];
        let mut q = std::collections::VecDeque::new();
        for (i, t) in low.iter().enumerate() {
            q.push_back((t.clone(), vec![i]));
        }
        while let Some((t, w)) = q.pop_front() {
            if !insert(&mut b, t.clone(), R::from([(words.len(), 1)])) {
                continue;
            }
            for j in 0..5 {
                let v = cubic_raise(&t, j, true);
                if filter(&v) {
                    let mut x = w.clone();
                    x.push(j as usize);
                    q.push_back((v, x));
                }
            }
            words.push(w);
        }
        println!("low {} reachable {}", low.len(), words.len());
        (low, b, words)
    }
    type Stencil = M<(usize, usize, usize), i64>;
    fn convert(t: &Cov, low: &[Cov], b: &M<K, (Cov, R)>, w: &[Vec<usize>]) -> Stencil {
        let mut out = M::new();
        let mut chunks = M::new();
        for (&k, &x) in t {
            for j in 1..5 {
                if j > 1 && k[j] == k[j - 1] {
                    continue;
                }
                let mut z = k[1..].to_vec();
                z.remove(j - 1);
                add(
                    chunks
                        .entry((k[0] as usize, k[j] as usize))
                        .or_insert_with(Cov::new),
                    [0, 0, z[0], z[1], z[2]],
                    x,
                );
            }
        }
        for ((i, j), mut r) in chunks {
            let mut proof = r.clone();
            while let Some((&k, &x)) = r.first_key_value() {
                let (u, v) = &b[&k];
                for (&a, &y) in u {
                    add(&mut r, a, -x * y)
                }
                for (&a, &y) in v {
                    add(&mut out, (i, j, a), x * y)
                }
            }
            let den = 116121600i64;
            for x in proof.values_mut() {
                *x *= den;
            }
            for (&(_, _, n), &x) in out.range((i, j, 0)..=(i, j, usize::MAX)) {
                let mut s = low[w[n][0]].clone();
                for &root in &w[n][1..] {
                    s = cubic_raise(&s, root as u8, true)
                }
                let (mut a, mut b, mut c, mut d) = (P, x.rem_euclid(P), 0, 1);
                while b > 32767 {
                    let q = a / b;
                    (a, b) = (b, a - q * b);
                    (c, d) = (d, c - q * d);
                }
                assert_eq!(den % d, 0, "{b} {d}");
                let y = b * (den / d);
                for (k, z) in s {
                    *proof.entry(k).or_default() -= y * z
                }
            }
            assert!(proof.values().all(|&v| v == 0), "bad lift {i} {j}");
        }
        out
    }
    fn system(low: &[Cov], b: &M<K, (Cov, R)>, w: &[Vec<usize>]) -> Vec<[Stencil; 2]> {
        let mut seed = [Cov::new(), Cov::new()];
        for idx in 0..2 {
            for l in std::fs::read_to_string(format!("row36960_{idx}.tsv"))
                .unwrap()
                .lines()
            {
                let a = l
                    .split_whitespace()
                    .map(|s| s.parse::<i64>().unwrap())
                    .collect::<Vec<_>>();
                let mut k: K = std::array::from_fn(|i| 31 - a[i] as u8);
                k[1..].sort();
                let u = k.iter().map(|&z| sg(z as usize & 21)).product::<i64>();
                add(&mut seed[idx], k, u * a[5]);
            }
        }
        let mut q = std::collections::VecDeque::from([(seed, 0usize)]);
        let mut full = M::new();
        let mut candidates = vec![];
        let mut pos = M::new();
        while let Some((t, k)) = q.pop_front() {
            if !insert(&mut full, t[0].clone(), M::new()) {
                continue;
            }
            for j in [0, 1, 2, 3, 5] {
                let d = k + usize::from(j == 3);
                if d <= 1 {
                    q.push_back((t.each_ref().map(|v| lift(v, j, false)), d));
                }
            }
            for j in 0..5 {
                if k + usize::from(j >= 3) <= 1 {
                    insert(&mut pos, bump(&t[0], j, false), R::new());
                }
            }
            candidates.push(t);
        }
        let mut ops = vec![];
        println!("output {} raises {}", full.len(), pos.len());
        for t in &candidates {
            if insert(&mut pos, t[0].clone(), R::new()) {
                let s = t.each_ref().map(|v| convert(v, low, b, w));
                println!("{} + {} terms", s[0].len(), s[1].len());
                ops.push(s);
            }
        }
        assert_eq!((full.len(), ops.len()), (118, 8));
        ops
    }
    fn second(low: &[Cov], b: &M<K, (Cov, R)>, w: &[Vec<usize>]) -> Vec<[Stencil; 2]> {
        let mut seed = [Cov::new(), Cov::new()];
        for idx in 0..2 {
            for l in std::fs::read_to_string(format!("row4224_{idx}.tsv"))
                .unwrap()
                .lines()
            {
                let a = l
                    .split_whitespace()
                    .map(|s| s.parse::<i64>().unwrap())
                    .collect::<Vec<_>>();
                let mut k: K = std::array::from_fn(|i| 31 - a[i] as u8);
                k[1..].sort();
                let u = k.iter().map(|&z| sg(z as usize & 21)).product::<i64>();
                add(&mut seed[idx], k, u * a[5]);
            }
        }
        let mut q = std::collections::VecDeque::from([(seed, 0usize)]);
        let mut full = M::new();
        let mut candidates = vec![];
        let mut pos = M::new();
        while let Some((t, k)) = q.pop_front() {
            if !insert(&mut full, t[0].clone(), M::new()) {
                continue;
            }
            for j in [0, 1, 2, 3, 5] {
                let d = k + usize::from(j == 3);
                if d == 0 {
                    q.push_back((t.each_ref().map(|v| lift(v, j, false)), d));
                }
            }
            for j in 0..5 {
                if k + usize::from(j >= 3) == 0 {
                    insert(&mut pos, bump(&t[0], j, false), R::new());
                }
            }
            candidates.push(t);
        }
        let mut ops = vec![];
        println!("output {} raises {}", full.len(), pos.len());
        for t in &candidates {
            if insert(&mut pos, t[0].clone(), R::new()) {
                let s = t.each_ref().map(|v| convert(v, low, b, w));
                println!("{} + {} terms", s[0].len(), s[1].len());
                ops.push(s);
            }
        }
        assert_eq!((full.len(), ops.len()), (4, 4));
        ops
    }
    fn rat(x: i64) -> (i64, i64) {
        let (mut a, mut b, mut c, mut d) = (P, x.rem_euclid(P), 0, 1);
        while b > 32767 {
            let q = a / b;
            (a, b) = (b, a - q * b);
            (c, d) = (d, c - q * d);
        }
        assert!(d.abs() <= 32768 && (x * d - b) % P == 0);
        (b * d.signum(), d.abs())
    }
    fn gcd(a: i64, b: i64) -> i64 {
        if b == 0 {
            a.abs()
        } else {
            gcd(b, a % b)
        }
    }
    fn exact(x: &R) -> R {
        let z = x.values().fold(1, |d, &x| {
            let q = rat(x).1;
            d / gcd(d, q) * q
        });
        x.iter()
            .map(|(&i, &v)| {
                let (a, b) = rat(v);
                (i, a * (z / b))
            })
            .collect()
    }
    fn step(r: R, j: usize, even: &[usize]) -> R {
        let mut t = R::new();
        for (m, y) in r {
            for &a in even {
                if m >> (a / 2) & 1 == 0 {
                    continue;
                }
                let b = match j {
                    4 if a & 24 == 0 => a + 24,
                    0..=3 if a >> j & 3 == 2 => a ^ (3 << j),
                    _ => continue,
                };
                if m >> (b / 2) & 1 == 1 {
                    continue;
                }
                let k = m ^ (1 << (a / 2));
                let sign = sg((m & ((1 << (a / 2)) - 1)) ^ (k & ((1 << (b / 2)) - 1)));
                *t.entry(k | (1 << (b / 2))).or_default() += y * sign;
            }
        }
        t.retain(|_, v| *v != 0);
        t
    }
    use num_bigint::BigInt as I;
    use num_integer::Integer;
    use num_traits::{One, Zero};
    type Z = M<usize, I>;
    type Basis = M<usize, Z>;
    fn primitive(z: &mut Z) {
        z.retain(|_, v| !v.is_zero());
        let g = z.values().fold(I::zero(), |g, y| g.gcd(y));
        if !g.is_zero() && !g.is_one() {
            for v in z.values_mut() {
                *v /= &g;
            }
        }
    }
    fn reduce(rows: Vec<Z>, cost: &mut usize) -> Basis {
        let mut b = Basis::new();
        let mut rows = rows;
        rows.sort_by_key(|r| r.len());
        for mut r in rows {
            primitive(&mut r);
            while let Some((&i, x)) = r.first_key_value() {
                if let Some(t) = b.get(&i) {
                    *cost += t.len();
                    assert!(*cost < 15000000);
                    let f = &t[&i];
                    let g = f.gcd(x);
                    let (l, m) = (f / &g, x / &g);
                    for v in r.values_mut() {
                        *v *= &l;
                    }
                    for (&j, v) in t {
                        *r.entry(j).or_default() -= &m * v;
                    }
                    primitive(&mut r);
                } else {
                    b.insert(i, r);
                    break;
                }
            }
        }
        b
    }
    fn null(b: &Basis, n: usize) -> Vec<Z> {
        let mut ans = vec![];
        for i in 0..n {
            if b.contains_key(&i) {
                continue;
            }
            let mut v = Z::from([(i, I::one())]);
            for (&j, r) in b.iter().rev() {
                let x = r
                    .iter()
                    .filter_map(|(k, y)| v.get(k).map(|a| a * y))
                    .sum::<I>();
                if x.is_zero() {
                    continue;
                }
                let g = x.gcd(&r[&j]);
                let a = &r[&j] / &g;
                for w in v.values_mut() {
                    *w *= &a;
                }
                v.insert(j, -x / g);
                primitive(&mut v);
            }
            ans.push(v);
        }
        ans
    }
    fn extra(
        name: &str,
        depth: usize,
        low: &[Cov],
        b: &M<K, (Cov, R)>,
        w: &[Vec<usize>],
    ) -> Vec<[Stencil; 2]> {
        let mut seed = [Cov::new(), Cov::new()];
        for idx in 0..2 {
            for l in std::fs::read_to_string(if name == "3520" {
                "function3520.tsv".to_string()
            } else {
                format!("row{name}_{idx}.tsv")
            })
            .unwrap()
            .lines()
            {
                let a = l
                    .split_whitespace()
                    .map(|s| s.parse::<i64>().unwrap())
                    .collect::<Vec<_>>();
                let mut k: K = std::array::from_fn(|i| 31 - a[i] as u8);
                k[1..].sort();
                let u = k.iter().map(|&z| sg(z as usize & 21)).product::<i64>();
                add(&mut seed[idx], k, u * a[5]);
            }
        }
        let mut q = std::collections::VecDeque::from([(seed, 0usize)]);
        let mut full = M::new();
        let mut candidates = vec![];
        let mut pos = M::new();
        while let Some((t, k)) = q.pop_front() {
            if !insert(&mut full, t[0].clone(), M::new()) {
                continue;
            }
            for j in [0, 1, 2, 3, 5] {
                let d = k + usize::from(j == 3);
                if d <= depth {
                    q.push_back((t.each_ref().map(|v| lift(v, j, false)), d));
                }
            }
            for j in 0..5 {
                if k + usize::from(j >= 3) <= depth {
                    insert(&mut pos, bump(&t[0], j, false), R::new());
                }
            }
            candidates.push(t);
        }
        let mut ops = vec![];
        println!("output {} raises {}", full.len(), pos.len());
        for t in &candidates {
            if insert(&mut pos, t[0].clone(), R::new()) {
                let s = t.each_ref().map(|v| convert(v, low, b, w));
                println!("{} + {} terms", s[0].len(), s[1].len());
                ops.push(s);
            }
        }
        println!("extra {name} probes {}", ops.len());
        ops
    }
    fn rest(q: &[[Z; 2]], h: &[Z]) -> Vec<[Z; 2]> {
        q.iter()
            .map(|s| {
                s.each_ref().map(|r| {
                    h.iter()
                        .enumerate()
                        .filter_map(|(i, v)| {
                            let a = v
                                .iter()
                                .filter_map(|(j, z)| r.get(j).map(|y| z * y))
                                .sum::<I>();
                            if a.is_zero() {
                                None
                            } else {
                                Some((i, a))
                            }
                        })
                        .collect::<Z>()
                })
            })
            .filter(|s| s.iter().any(|r| !r.is_empty()))
            .collect()
    }
    fn push(h: &mut M<usize, R>, mut r: R, cost: &mut usize) {
        while let Some((&j, &a)) = r.first_key_value() {
            if let Some(t) = h.get(&j) {
                *cost += t.len();
                assert!(*cost < 15000000);
                for (&i, &v) in t {
                    inc(&mut r, i, -a * v);
                }
            } else {
                let z = power(a, P - 2);
                for x in r.values_mut() {
                    *x = *x * z % P;
                }
                h.insert(j, r);
                break;
            }
        }
    }
    fn piv(q: &[[Z; 2]], a: usize, m: usize, cost: &mut usize) -> Vec<Z> {
        let mut b = M::new();
        let mut rr: Vec<_> = q
            .iter()
            .map(|v| {
                v[a].iter()
                    .filter_map(|(&i, x)| {
                        let y = i64::try_from(x % P).unwrap();
                        (y != 0).then_some((i, y))
                    })
                    .collect::<R>()
            })
            .collect();
        rr.sort_by_key(|r| r.len());
        for v in rr {
            push(&mut b, v, cost);
            if b.len() == m {
                break;
            }
        }
        b.keys().map(|&i| Z::from([(i, I::one())])).collect()
    }
    fn lift_at(
        rows: &M<(usize, usize), [Z; 2]>,
        m: usize,
        idx: i64,
        case: i64,
        cost: &mut usize,
    ) -> Vec<usize> {
        let mut q = vec![];
        for (&(l, _), [a, b]) in rows {
            let mut v = b.clone();
            let mut u = a.clone();
            if l < 8 {
                for (&j, x) in b {
                    *u.entry(j).or_default() -= x;
                }
                v = u.clone();
            } else {
                if (l < 12) != (idx == 7) {
                    continue;
                }
                if case == 1 {
                    v = a.clone();
                    for (&j, x) in b {
                        *v.entry(j).or_default() += 63 * x;
                    }
                }
            }
            v.retain(|_, x| !x.is_zero());
            u.retain(|_, x| !x.is_zero());
            q.push([v, u]);
        }
        let sel = piv(&q, 1, m, cost);
        assert_eq!(sel.len(), m);
        q = rest(&q, &sel);
        let mut sizes = vec![];
        for _ in 0..=m {
            let rr = piv(&q, 0, m, cost);
            sizes.push(m - rr.len());
            if rr.len() == m {
                return sizes;
            }
            let a = reduce(q.iter().map(|r| r[0].clone()).collect(), cost);
            assert_eq!(a.len(), rr.len());
            let h = null(&a, m);
            let mut shift = rest_keep(&q, &h);
            let mut next = rest_keep(&q, &rr);
            for (row, [zero, r]) in next.iter_mut().zip(shift.drain(..)) {
                assert!(zero.is_empty());
                for (i, x) in r {
                    row[0].insert(rr.len() + i, x);
                }
            }
            q = next;
        }
        panic!("no unit minor")
    }
    fn rest_keep(q: &[[Z; 2]], h: &[Z]) -> Vec<[Z; 2]> {
        q.iter()
            .map(|s| {
                s.each_ref().map(|r| {
                    h.iter()
                        .enumerate()
                        .filter_map(|(i, v)| {
                            let a = v
                                .iter()
                                .filter_map(|(j, z)| r.get(j).map(|y| z * y))
                                .sum::<I>();
                            (!a.is_zero()).then_some((i, a))
                        })
                        .collect::<Z>()
                })
            })
            .collect()
    }
    pub fn check() {
        let (low, b, words) = basis();
        let mut ops = system(&low, &b, &words);
        ops.extend(extra("1408", 1, &low, &b, &words));
        ops.extend(extra("10240", 2, &low, &b, &words));
        let mut tasks = M::<W, Vec<i64>>::new();
        for l in std::fs::read_to_string("g_wanted.txt").unwrap().lines() {
            let v = l
                .split_whitespace()
                .map(|s| s.parse::<i64>().unwrap())
                .collect::<Vec<_>>();
            tasks
                .entry(v[..5].try_into().unwrap())
                .or_default()
                .push(v[5]);
        }
        let mut dims = M::<W, (usize, usize)>::new();
        for l in std::fs::read_to_string("g_char.txt").unwrap().lines() {
            let v = l
                .split_whitespace()
                .map(|s| s.parse::<i64>().unwrap())
                .collect::<Vec<_>>();
            dims.insert(
                v[..5].try_into().unwrap(),
                (v[7] as usize, (v[8] + v[5]) as usize),
            );
        }
        let slice = std::env::args().nth(1).unwrap().parse::<usize>().unwrap();
        let mut count = 0;
        let mu = low
            .iter()
            .map(|s| wt(*s.keys().next().unwrap()))
            .collect::<Vec<_>>();
        let even = (0usize..32)
            .filter(|x| x.count_ones() % 2 == 0)
            .collect::<Vec<_>>();
        let mut tabs = M::<W, Vec<(usize, usize)>>::new();
        for m in 0..65536usize {
            let w: W = std::array::from_fn(|i| {
                even.iter()
                    .filter(|&&k| m >> (k / 2) & 1 == 1)
                    .map(|a| if a >> i & 1 == 1 { 1 } else { -1 })
                    .sum()
            });
            for (h, q) in mu.iter().enumerate() {
                let u = std::array::from_fn(|i| w[i] - q[i]);
                if dom(u) && u[4] >= 0 {
                    tabs.entry(u).or_default().push((h, m));
                }
            }
        }
        println!("weights {}", tabs.len());
        for (u, vs) in tabs {
            let Some(bits) = tasks.get(&u) else { continue };
            let j = count;
            count += 1;
            if j % 3 != slice {
                continue;
            }
            let mut cost = 0;
            let n = vs.len();
            let mut eq = M::new();
            for (i, &(h, m)) in vs.iter().enumerate() {
                let z = mu[h];
                for j in 0..5 {
                    let mut r = R::from([(m, 1)]);
                    let k = if j == 4 {
                        -z[3] - z[4]
                    } else {
                        z[j + 1] - z[j]
                    };
                    assert!(k >= 0 && k % 2 == 0);
                    for _ in 0..=k / 2 {
                        r = raise(r, j, &even)
                    }
                    for (t, y) in r {
                        inc(eq.entry((j, h, t)).or_default(), i, y)
                    }
                }
            }
            let ker0 = ker(eq, n, &mut cost);
            let n = ker0.len();
            if n == 0 {
                continue;
            }
            let mut rows = M::<(usize, usize), [Z; 2]>::new();
            for (col, t) in ker0.iter().enumerate() {
                let v = exact(t);
                let mut vs0 = vec![R::new(); mu.len()];
                for (&i, &x) in &v {
                    let (h, m) = vs[i];
                    vs0[h].insert(m, x);
                }
                for (h, &z) in mu.iter().enumerate() {
                    for j in 0..5 {
                        let mut x = vs0[h].clone();
                        for _ in 0..=if j == 4 {
                            (-z[3] - z[4]) / 2
                        } else {
                            (z[j + 1] - z[j]) / 2
                        } {
                            x = step(x, j, &even);
                        }
                        assert!(x.is_empty());
                    }
                }
                let mut cache = M::new();
                for (l, op) in ops.iter().enumerate() {
                    if l >= 12 && !bits.contains(&0) {
                        continue;
                    }
                    for (idx, st) in op.iter().enumerate() {
                        for (&(a, b, i), &coef) in st {
                            let (num, d) = rat(coef);
                            assert_eq!(116121600 % d, 0);
                            let c = (num as i128) * (116121600 / d) as i128;
                            let w = cache.entry(i).or_insert_with(|| {
                                let w = &words[i];
                                let mut x = vs0[w[0]].clone();
                                for &j in &w[1..] {
                                    x = step(x, j, &even)
                                }
                                x
                            });
                            for (&m, &y) in w.iter() {
                                if let Some((m, f)) = act(m, b) {
                                    if let Some((m, g)) = act(m, a) {
                                        *rows.entry((l, m)).or_default()[idx]
                                            .entry(col)
                                            .or_default() += c * (y * f * g) as i128;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            let (d, m) = dims[&u];
            assert_eq!(d, n);
            for &case in bits {
                for idx in [7, 9] {
                    if idx == 9 && case == 1 {
                        continue;
                    }
                    let sizes = lift_at(&rows, m, idx, case, &mut cost);
                    println!(
                        "unit {u:?} {case} {idx} raw {d} needed {m} defects {sizes:?} cost {cost}"
                    );
                }
            }
        }
        println!("complete {slice} {count}");
    }
}
fn main() {
    model::check()
}
