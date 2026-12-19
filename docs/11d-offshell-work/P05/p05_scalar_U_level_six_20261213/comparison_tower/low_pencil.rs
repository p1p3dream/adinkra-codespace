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
    pub fn join() {
        let (low, b, words) = basis();
        let mut ops = system(&low, &b, &words);
        ops.extend(second(&low, &b, &words));
        let mut group = vec![0; ops.len()];
        for (name, depth, id) in [("1408", 1, 2), ("10240", 2, 3)] {
            let new = extra(name, depth, &low, &b, &words);
            group.extend(vec![id; new.len()]);
            ops.extend(new);
        }
        let selection = std::fs::read_to_string(std::env::args().nth(1).unwrap()).unwrap();
        let weights = selection
            .lines()
            .map(|l| {
                l.split_whitespace()
                    .map(|q| q.parse::<i64>().unwrap())
                    .collect::<Vec<_>>()
            })
            .map(|v| (v[..5].try_into().unwrap(), [v[5], v[6]]))
            .collect::<M<W, [i64; 2]>>();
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
        let mut cost = 0;
        let mut var = 0;
        let mut multi = 0;
        for (u, vs) in tabs {
            let Some(limits) = weights.get(&u) else {
                continue;
            };
            let n = vs.len();
            var += n;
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
            multi += ker0.len();
            let n = ker0.len();
            if n == 0 {
                continue;
            }
            let mut rows = M::<(usize, usize), [R; 2]>::new();
            for (col, t) in ker0.iter().enumerate() {
                let mut vs0 = vec![R::new(); low.len()];
                for (&i, &k) in t {
                    let (h, m) = vs[i];
                    vs0[h].insert(m, k);
                }
                let mut cache = M::new();
                for (l, op) in ops.iter().enumerate() {
                    for (idx, stencil) in op.iter().enumerate() {
                        for (&(a, b, j), &c) in stencil {
                            let vector = cache.entry(j).or_insert_with(|| {
                                let word = &words[j];
                                let mut y = vs0[word[0]].clone();
                                for &r in &word[1..] {
                                    y = raise(y, r, &even);
                                }
                                y
                            });
                            for (&m, &y) in vector.iter() {
                                if let Some((b0, f)) = act(m, b) {
                                    if let Some((h, g)) = act(b0, a) {
                                        inc(
                                            &mut rows.entry((l, h)).or_default()[idx],
                                            col,
                                            c * f * g * y,
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            }
            for (p, &bound) in limits.iter().enumerate() {
                if bound == 0 {
                    continue;
                }
                let mut base = M::new();
                for (&(l, k), [a, b]) in &rows {
                    if l < 8 {
                        if p == 0 {
                            base.insert((l, k, 0), a.clone());
                            base.insert((l, k, 1), b.clone());
                        } else {
                            let mut c = a.clone();
                            for (&j, &v) in b {
                                inc(&mut c, j, -v);
                            }
                            base.insert((l, k, 0), c);
                        }
                    } else if l < 12 && p == 1 {
                        base.insert((l, k, 1), b.clone());
                    }
                }
                let basis = ker(base, n, &mut cost);
                let mut stack = [M::new(), M::new(), M::new(), M::new(), M::new()];
                for (&(l, k), op) in &rows {
                    if l < 12 {
                        continue;
                    }
                    for (idx, r) in op.iter().enumerate() {
                        if idx == 1 && group[l] == 1 {
                            continue;
                        }
                        let mut s = R::new();
                        for (i, c) in basis.iter().enumerate() {
                            let val = r
                                .iter()
                                .map(|(j, a)| c.get(j).copied().unwrap_or(0) * a % P)
                                .sum::<i64>()
                                % P;
                            if val != 0 {
                                s.insert(i, val);
                            }
                        }
                        if !s.is_empty() {
                            stack[(group[l] - 1) * 2 + idx - usize::from(group[l] > 1)]
                                .insert((l, k, 0), s);
                        }
                    }
                }
                for idx in [1, 3] {
                    let a = &stack[idx];
                    let b = &stack[idx + 1];
                    let k = bound as usize;
                    let mut mat = M::new();
                    for (&i, v) in a.iter() {
                        mat.insert(i, v.clone());
                    }
                    for (&i, v) in b.iter() {
                        for (&j, &x) in v {
                            mat.entry(i)
                                .or_insert_with(R::new)
                                .insert(j + basis.len(), x);
                        }
                    }
                    let mut rr = mat.into_values().collect::<Vec<_>>();
                    rr.sort_by_key(|r| r.len());
                    let mut h = M::new();
                    for r in rr {
                        push(&mut h, r, &mut cost);
                        if h.len() == 2 * k {
                            break;
                        }
                    }
                    let horizontal = h.len();
                    assert!(horizontal <= k * 2);
                    let sel = h
                        .keys()
                        .copied()
                        .filter(|i| *i < basis.len())
                        .collect::<Vec<_>>();
                    assert_eq!(sel.len(), k);
                    let mut oper = vec![R::new(); k];
                    let mut kill = M::new();
                    for (&i, row) in &h {
                        let mut r = R::new();
                        for (j, &u) in sel.iter().enumerate() {
                            if let Some(&v) = row.get(&(u + basis.len())) {
                                r.insert(j, v);
                            }
                        }
                        if i >= basis.len() {
                            push(&mut kill, r, &mut cost);
                        }
                    }
                    assert_eq!(kill.len() + k, horizontal);
                    if horizontal < 2 * k {
                        for j in (0..k).rev() {
                            let mut r = R::new();
                            for (l, &z) in sel.iter().enumerate() {
                                if let Some(&a) = h[&sel[j]].get(&(z + basis.len())) {
                                    inc(&mut r, l, a);
                                }
                                if l > j {
                                    if let Some(&x) = h[&sel[j]].get(&z) {
                                        for (&i, &v) in &oper[l] {
                                            inc(&mut r, i, -x * v);
                                        }
                                    }
                                }
                            }
                            oper[j] = r;
                        }
                        loop {
                            let n = kill.len();
                            for v in kill.clone().values() {
                                let mut t = R::new();
                                for (&i, &x) in v {
                                    for (&j, &y) in &oper[i] {
                                        inc(&mut t, j, x * y);
                                    }
                                }
                                push(&mut kill, t, &mut cost);
                            }
                            if n == kill.len() || kill.len() == k {
                                break;
                            }
                        }
                    }
                    let piv = (0..k).filter(|i| !kill.contains_key(i)).collect::<Vec<_>>();
                    let mut vals = vec![];
                    for &j in &piv {
                        let mut r = oper[j].clone();
                        for (&i, row) in &kill {
                            if let Some(&x) = r.get(&i) {
                                for (&l, &y) in row {
                                    inc(&mut r, l, -x * y);
                                }
                            }
                        }
                        vals.push(
                            piv.iter()
                                .map(|i| r.get(i).copied().unwrap_or(0).rem_euclid(P))
                                .collect::<Vec<_>>(),
                        );
                    }
                    println!("pencil {p} {} {u:?} raw {n} base {} k {k} horizontal {horizontal} left {} operator {vals:?} cost {cost}",if idx==1{1408}else{10240},n-basis.len(),piv.len());
                }
            }
        }
        println!("terms {multi} variables {var} meter {cost}");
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
}
fn main() {
    model::join()
}
