use std::collections::BTreeMap as Map;
fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}
fn put<K: Ord + Copy>(r: &mut Map<K, i128>, k: K, x: i128) {
    *r.entry(k).or_default() += x;
    if r[&k] == 0 {
        r.remove(&k);
    }
}
fn pivot<K: Ord + Copy>(b: &mut Map<K, Map<K, i128>>, mut v: Map<K, i128>) -> bool {
    while let Some((&k, _)) = v.last_key_value() {
        let g = v.values().copied().fold(0, gcd);
        for x in v.values_mut() {
            *x /= g
        }
        if let Some(t) = b.get(&k) {
            let (a, d) = (v[&k], t[&k]);
            let c = gcd(a, d);
            for x in v.values_mut() {
                *x *= d / c
            }
            for (&j, &y) in t {
                put(&mut v, j, -a / c * y)
            }
        } else {
            b.insert(k, v);
            return true;
        }
    }
    false
}
fn inputs() -> Vec<Map<[u8; 2], i128>> {
    let seed = Map::from([
        ([3, 31], 1i128),
        ([7, 27], -1),
        ([11, 23], 1),
        ([15, 19], -1),
    ]);
    let mut v = vec![];
    let mut seen = Map::new();
    let mut q = std::collections::VecDeque::from([seed]);
    while let Some(b) = q.pop_front() {
        if b.is_empty() || !pivot(&mut seen, b.clone()) {
            continue;
        }
        v.push(b.clone());
        for j in 0..5 {
            let mut c = Map::new();
            for (&k, &n) in &b {
                for t in 0..2 {
                    if k[t] >> j & 3 != 1 {
                        continue;
                    }
                    let mut z = k;
                    z[t] ^= if j == 4 { 16 } else { 3 << j };
                    z.sort();
                    put(&mut c, z, n);
                }
            }
            q.push_back(c);
        }
    }
    assert_eq!(seen.len(), 55);
    v
}
type W = [i8; 4];
const P: i64 = 2147483647;
type V = Map<usize, i64>;
fn s(i: usize) -> i64 {
    if i.count_ones() % 2 == 1 {
        -1
    } else {
        1
    }
}
fn wt(i: usize) -> W {
    std::array::from_fn(|j| 2 * ((i >> j) & 1) as i8 - 1)
}
fn add(a: W, b: W) -> W {
    std::array::from_fn(|i| a[i] + b[i])
}
fn inc(v: &mut V, i: usize, x: i64) {
    let b = v.entry(i).or_default();
    *b = (*b + x) % P;
    if *b == 0 {
        v.remove(&i);
    }
}
fn ax(v: &mut V, z: &V, c: i64) {
    for (&i, &b) in z {
        inc(v, i, b * c)
    }
}
fn inv(mut a: i64) -> i64 {
    assert_ne!(a % P, 0);
    let mut x = 1;
    for j in 0..31 {
        if ((P - 2) >> j) & 1 != 0 {
            x = x * a % P
        }
        a = a * a % P
    }
    x
}
fn scale(a: &mut V, c: i64) {
    for z in a.values_mut() {
        *z = *z * c % P
    }
}
#[derive(Default)]
struct Frame(Map<usize, (V, V)>);
impl Frame {
    fn project(&self, mut v: V) -> (V, V) {
        let mut w = V::new();
        while let Some((&i, &n)) = v.first_key_value() {
            let Some((b, d)) = self.0.get(&i) else { break };
            ax(&mut v, b, -n);
            ax(&mut w, d, n)
        }
        (v, w)
    }
    fn coords(&self, v: V) -> V {
        let (a, b) = self.project(v);
        assert!(a.is_empty());
        b
    }
    fn push(&mut self, v: V, h: usize) -> bool {
        let (mut w, mut z) = self.project(v);
        if w.is_empty() {
            return false;
        }
        let (&i, &a) = w.first_key_value().unwrap();
        let a = inv(a);
        scale(&mut w, a);
        inc(&mut z, h, -1);
        scale(&mut z, -a);
        self.0.insert(i, (w, z));
        true
    }
}
fn letter(i: usize, j: usize) -> Option<(usize, i64)> {
    let a = j % 4;
    let up = j < 4;
    let mask = if a == 3 { 8 } else { 3 << a };
    if i & mask != if up { mask - (1 << a) } else { 1 << a } {
        return None;
    }
    Some((i ^ mask, if a == 3 { s(i & 16) } else { 1 }))
}
fn null(cols: &[usize], mut op: impl FnMut(usize, usize) -> V) -> (Vec<V>, usize) {
    let mut eq = Map::<usize, V>::new();
    for &i in cols {
        for j in 0..4 {
            for (h, n) in op(i, j) {
                inc(eq.entry(h * 4 + j).or_default(), i, n)
            }
        }
    }
    let mut rows: Vec<_> = eq.into_values().collect();
    rows.sort_by_key(|v| v.len());
    let mut b = Map::<usize, V>::new();
    let mut cost = 0;
    for mut v in rows {
        while let Some((&i, &n)) = v.first_key_value() {
            if let Some(w) = b.get(&i) {
                cost += w.len();
                assert!(cost < 15_000_000, "block budget");
                ax(&mut v, w, -n)
            } else {
                scale(&mut v, inv(n));
                b.insert(i, v);
                break;
            }
        }
    }
    let mut out = vec![];
    for &x in cols {
        if b.contains_key(&x) {
            continue;
        }
        let mut v = V::from([(x, 1)]);
        for (&j, z) in b.iter().rev() {
            let mut q = 0;
            for (&i, &n) in z {
                q = (q + n * v.get(&i).copied().unwrap_or_default()) % P
            }
            inc(&mut v, j, -q)
        }
        for j in 0..4 {
            let mut a = V::new();
            for (&i, &n) in &v {
                ax(&mut a, &op(i, j), n)
            }
            assert!(a.is_empty())
        }
        out.push(v)
    }
    (out, cost)
}
fn dom(w: W) -> bool {
    w[0] >= w[1] && w[1] >= w[2] && w[2] >= w[3] && w[3] >= 0
}
fn apply(v: &V, mut op: impl FnMut(usize) -> V) -> V {
    let mut z = V::new();
    for (&h, &n) in v {
        ax(&mut z, &op(h), n)
    }
    z
}
type Pair = Map<[u8; 2], i128>;
struct Source {
    frame: Frame,
    words: Vec<(usize, Vec<usize>)>,
    tops: Vec<(usize, W)>,
    pairs: Vec<Pair>,
}
fn source() -> Source {
    let pairs = inputs();
    let mut basis = Frame::default();
    let index = |mut k: [u8; 2]| {
        k.sort();
        32 * k[0] as usize + k[1] as usize
    };
    for (b, t) in pairs.iter().enumerate() {
        assert!(basis.push(t.iter().map(|(&k, &n)| (index(k), n as i64)).collect(), b))
    }
    let mut actions = vec![vec![V::new(); 1760]; 8];
    let mut gr = Map::<(usize, W), Vec<usize>>::new();
    for (b, t) in pairs.iter().enumerate() {
        let &[x, y] = t.keys().next().unwrap();
        let x = x as usize;
        let y = y as usize;
        for i in 0..32 {
            let w = add(add(wt(x), wt(y)), wt(i)).map(|x| -x);
            if dom(w) {
                gr.entry((3 - (x / 16 + y / 16 + i / 16), w))
                    .or_default()
                    .push(b * 32 + i)
            }
        }
        for j in 0..8 {
            let mut r = V::new();
            for (&k, &n) in t {
                for l in 0..2 {
                    if let Some((u, a)) = letter(k[l] as usize, j) {
                        let mut p = k;
                        p[l] = u as u8;
                        inc(&mut r, index(p), a * n as i64)
                    }
                }
            }
            let r = basis.coords(r);
            for i in 0..32 {
                for (&l, &n) in &r {
                    inc(&mut actions[j][32 * l + i], b * 32 + i, -n)
                }
                if let Some((u, a)) = letter(i, j) {
                    inc(&mut actions[j][32 * b + u], b * 32 + i, -a)
                }
            }
        }
    }
    let mut words = vec![];
    let mut frame = Frame::default();
    let mut tops = vec![];
    for ((r, w), ix) in gr {
        let (z, _) = null(&ix, |i, j| actions[j][i].clone());
        for v in z {
            let h = tops.len();
            tops.push((r, w));
            let mut q = std::collections::VecDeque::from([(v, vec![])]);
            while let Some((a, p)) = q.pop_front() {
                if !frame.push(a.clone(), words.len()) {
                    continue;
                }
                words.push((h, p.clone()));
                for j in 4..8 {
                    let mut t = p.clone();
                    t.push(j);
                    q.push_back((apply(&a, |i| actions[j][i].clone()), t))
                }
            }
        }
    }
    assert_eq!(words.len(), 1760);
    Source {
        frame,
        words,
        tops,
        pairs,
    }
}
fn c(x: usize, i: usize) -> Option<(usize, i64)> {
    if i < 16 {
        let b = 1 << (8 + i);
        return (x & b != 0).then(|| (x ^ b, s(x & (b - 1))));
    }
    let k = if i < 24 { i - 16 } else { 31 - i };
    let b = 1 << k;
    if (x & b == 0) != (i < 24) {
        return None;
    }
    Some((
        x ^ b,
        s(x & (b - 1)) * if i < 24 { 1 } else { 2 * s(i & 10) },
    ))
}
fn act(x: usize, j: usize) -> V {
    let mut z = V::new();
    for i in 0..16 {
        if let Some((l, a)) = letter(i, j) {
            if x & (1 << (8 + i)) != 0 && x & (1 << (8 + l)) == 0 {
                let m = x ^ (1 << (8 + i));
                inc(
                    &mut z,
                    m ^ (1 << (8 + l)),
                    a * s(x & ((1 << (8 + i)) - 1)) * s(m & ((1 << (8 + l)) - 1)),
                )
            }
            if let Some((m, b)) = c(x, 31 - l) {
                if let Some((u, d)) = c(m, 16 + i) {
                    inc(
                        &mut z,
                        u,
                        -letter(i + 16, j).unwrap().1 * s(l & 10) * b * d % P * 536870912,
                    )
                }
            }
        }
    }
    z
}
fn fwt(x: usize) -> W {
    let mut w = [0, 0, 0, -4];
    let mut a = x;
    while a != 0 {
        let i = a.trailing_zeros() as usize;
        a &= a - 1;
        w = add(w, if i < 8 { wt(15 - i) } else { wt(i - 8) })
    }
    w
}
fn control() {
    for j in 0..8 {
        for i in 0..32 {
            for x in (0..256).chain([0x24a537, 0xd87344, 0x5a08fb, 0xffffff]) {
                let cc = |x: usize, i| c(x, i).map_or(V::new(), |(m, v)| V::from([(m, v)]));
                let mut e = apply(&cc(x, i), |h| act(h, j));
                ax(&mut e, &apply(&act(x, j), |h| cc(h, i)), -1);
                if let Some((u, a)) = letter(i, j ^ 4) {
                    ax(&mut e, &cc(x, u), a)
                }
                assert!(e.is_empty(), "{x} {i} {j} {e:?}");
            }
        }
    }
}
