use std::collections::BTreeMap as Map;
type W = [i8; 5];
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
fn sparse(cols: &[usize], act: impl Fn(usize, usize) -> V) -> (Vec<V>, usize) {
    use std::collections::BTreeSet as Set;
    let mut eq = Map::<usize, V>::new();
    for &i in cols {
        for j in 0..5 {
            for (h, n) in act(i, j) {
                inc(eq.entry(h * 5 + j).or_default(), i, n)
            }
        }
    }
    let mut rows: Vec<_> = eq.into_values().collect();
    let mut ids = Map::<usize, Set<usize>>::new();
    let mut queue = Set::new();
    for (k, z) in rows.iter().enumerate() {
        queue.insert((z.len(), k));
        for &i in z.keys() {
            ids.entry(i).or_default().insert(k);
        }
    }
    let mut piv = vec![];
    let mut cost = 0;
    let mut free: Set<_> = cols.iter().copied().collect();
    while !queue.is_empty() {
        let (_, k, i) = queue
            .iter()
            .take(48)
            .map(|&(n, k)| {
                let (&i, d) = rows[k]
                    .keys()
                    .map(|i| (i, ids[i].len()))
                    .min_by_key(|x| x.1)
                    .unwrap();
                ((n - 1) * (d - 1), k, i)
            })
            .min()
            .unwrap();
        let mut v = std::mem::take(&mut rows[k]);
        queue.remove(&(v.len(), k));
        for h in v.keys() {
            ids.get_mut(h).unwrap().remove(&k);
        }
        let s = inv(v[&i]);
        scale(&mut v, s);
        free.remove(&i);
        let list: Vec<_> = ids[&i].iter().copied().collect();
        for j in list {
            let a = &mut rows[j];
            let n = a[&i];
            cost += v.len();
            assert!(cost < 15000000, "sparse block bound");
            queue.remove(&(a.len(), j));
            for (&x, &c) in &v {
                let p = a.contains_key(&x);
                inc(a, x, -c * n);
                if !a.contains_key(&x) {
                    ids.get_mut(&x).unwrap().remove(&j);
                } else if !p {
                    ids.get_mut(&x).unwrap().insert(j);
                }
            }
            if !a.is_empty() {
                queue.insert((a.len(), j));
            }
        }
        piv.push((i, v));
    }
    let mut out = vec![];
    for x in free {
        let mut v = V::from([(x, 1)]);
        for (i, z) in piv.iter().rev() {
            let mut t = 0;
            for (&h, &n) in z {
                t = (t + n * v.get(&h).copied().unwrap_or(0)) % P
            }
            inc(&mut v, *i, -t)
        }
        out.push(v)
    }
    (out, cost)
}
fn letter(i: usize, j: usize) -> Option<usize> {
    let l = j % 5;
    let m = if l == 4 { 16 } else { 3 << l };
    (i & m == if j < 5 { m - (1 << l) } else { 1 << l }).then_some(i ^ m)
}
fn apply(v: &V, f: impl Fn(usize) -> V) -> V {
    let mut t = V::new();
    for (&i, &n) in v {
        ax(&mut t, &f(i), n)
    }
    t
}
fn key(mut a: [usize; 3]) -> usize {
    a.sort();
    a[0] * 1024 + a[1] * 32 + a[2]
}
fn dual(i: usize, j: usize) -> V {
    let a = [i / 1024, i / 32 % 32, i % 32];
    let mut t = V::new();
    for l in 0..3 {
        if l > 0 && a[l] == a[l - 1] {
            continue;
        }
        if let Some(m) = letter(a[l], (j + 5) % 10) {
            let mut b = a;
            b[l] = m;
            inc(
                &mut t,
                key(b),
                -(b.iter().filter(|&&x| x == m).count() as i64),
            )
        }
    }
    t
}
const HIGH: [W; 2] = [[3; 5], [3, 3, 1, 1, 1]];
struct Cover {
    terms: Map<(usize, usize), V>,
    words: Vec<(usize, Vec<usize>)>,
}
fn line_cover(file:&str) -> Cover {
    let mut frame = Frame::default();
    let mut words = vec![];
    for (h, &y) in HIGH.iter().enumerate() {
        let mut cols = vec![];
        for a in 0..32 {
            for b in a..32 {
                for c in b..32 {
                    if add(add(wt(a), wt(b)), wt(c)) == y {
                        cols.push(key([a, b, c]))
                    }
                }
            }
        }
        let (z, _) = sparse(&cols, |i, j| dual(i, j + 5));
        assert_eq!(z.len(), 1);
        let mut q = std::collections::VecDeque::from([(z[0].clone(), vec![])]);
        while let Some((v, p)) = q.pop_front() {
            if !frame.push(v.clone(), words.len()) {
                continue;
            }
            words.push((h, p.clone()));
            for j in 0..5 {
                let mut w = p.clone();
                w.push(j);
                q.push_back((apply(&v, |i| dual(i, j)), w))
            }
        }
        assert_eq!(words.len(), [4224, 5632][h])
    }
    let mut st = Map::<(usize, usize), V>::new();
    for l in std::fs::read_to_string(file).unwrap().lines() {
        let a: Vec<_> = l
            .split_whitespace()
            .map(|x| x.parse::<i64>().unwrap())
            .collect();
        for j in 1..=4 {
            if j > 1 && a[j] == a[j - 1] {
                continue;
            }
            let mut k = a[1..5].to_vec();
            k.remove(j - 1);
            inc(
                st.entry((a[0] as usize, a[j] as usize)).or_default(),
                key(std::array::from_fn(|i| k[i] as usize)),
                a[5],
            )
        }
    }
    for w in st.values_mut() {
        *w = frame.coords(std::mem::take(w))
    }
    Cover { terms: st, words }
}
struct Vector {
    weight: Vec<W>,
    act: Vec<Vec<V>>,
    mul: Vec<Vec<(usize, i64)>>,
}
fn vector() -> Vector {
    let mut basis = Frame::default();
    let mut a = vec![];
    let mut weight = vec![];
    let delta = |v: &V, j: usize| {
        let mut z = V::new();
        for (&u, &n) in v {
            let i = u / 32;
            let l = u % 32;
            if let Some(x) = letter(i, j) {
                inc(&mut z, 32 * x + l, n)
            }
            if let Some(x) = letter(l, j) {
                inc(&mut z, 32 * i + x, n)
            }
        }
        z
    };
    let mut q = std::collections::VecDeque::from([(0..32usize)
        .map(|i| (i * 32 + 31 - i, s(i & 10)))
        .collect::<V>()]);
    while let Some(v) = q.pop_front() {
        if !basis.push(v.clone(), a.len()) {
            continue;
        }
        let mut w = None;
        for (&r, &n) in &v {
            assert_eq!(v[&(r % 32 * 32 + r / 32)], n);
            let t = add(wt(r % 32), wt(r / 32)).map(|x| -x);
            assert_eq!(w.get_or_insert(t), &t)
        }
        weight.push(w.unwrap());
        for j in 0..10 {
            q.push_back(delta(&v, j))
        }
        a.push(v)
    }
    assert_eq!(a.len(), 11);
    let mut act = vec![vec![V::new(); 11]; 10];
    let mut mul = vec![vec![]; 32];
    for (i, v) in a.iter().enumerate() {
        for j in 0..10 {
            for (l, n) in basis.coords(delta(v, j)) {
                inc(&mut act[j][l], i, -n)
            }
        }
        for (&r, &n) in v {
            mul[r / 32].push((((i + 1) << 32) | (1 << (r % 32)), n))
        }
    }
    Vector { weight, act, mul }
}
const MASK: usize = (1usize << 32) - 1;
fn tr(x: usize, j: usize, v: Option<&Vector>) -> V {
    let mut m = x & MASK;
    let mut a = V::new();
    while m != 0 {
        let i = m.trailing_zeros() as usize;
        m &= m - 1;
        if let Some(l) = letter(i, j) {
            if x >> l & 1 == 0 {
                let r = x ^ (1 << i);
                inc(
                    &mut a,
                    r | (1 << l),
                    s(x & ((1 << i) - 1)) * s(r & ((1 << l) - 1)),
                )
            }
        }
    }
    if let Some(g) = v {
        for (&b, &n) in &g.act[j][(x >> 32) - 1] {
            inc(&mut a, ((b + 1) << 32) | (x & MASK), n)
        }
    }
    a
}
fn ext(m: usize) -> W {
    let mut w = [0; 5];
    let mut x = m;
    while x != 0 {
        let i = x.trailing_zeros();
        x &= x - 1;
        w = add(w, wt(i as usize))
    }
    w
}
fn low(h: usize, deg: usize, v: Option<&Vector>) -> Vec<V> {
    let mut left = Map::<(usize, W), Vec<usize>>::new();
    let mut cols = vec![];
    for i in 0..65536usize {
        left.entry((i.count_ones() as usize, ext(i)))
            .or_default()
            .push(i)
    }
    let w = v.map_or(vec![[0; 5]], |q| q.weight.clone());
    for y in 0..65536usize {
        if y.count_ones() as usize > deg {
            continue;
        }
        let b = ext(y << 16);
        for (i, &u) in w.iter().enumerate() {
            let a = add(add(u, b), HIGH[h]).map(|c| -c);
            if let Some(m) = left.get(&(deg - y.count_ones() as usize, a)) {
                for &x in m {
                    cols.push(((i + v.is_some() as usize) << 32) | (y << 16) | x)
                }
            }
        }
    }
    println!("start h{h} d{deg} V{} cols {}", v.is_some(), cols.len());
    let (z, n) = sparse(&cols, |i, j| tr(i, j + 5, v));
    for b in &z {
        for j in 5..10 {
            assert!(apply(b, |i| tr(i, j, v)).is_empty())
        }
    }
    println!("lowest {} work {n}", z.len());
    z
}
fn diff(x: usize, i: usize, v: Option<&Vector>) -> V {
    let mut z = V::new();
    let b = 1usize << i;
    if x & b != 0 {
        inc(&mut z, x ^ b, s(x & (b - 1)))
    }
    if let Some(v) = v {
        if x <= MASK {
            for &(r, n) in &v.mul[i] {
                let b = r & MASK;
                if x & b == 0 {
                    inc(&mut z, x | r, n * s(x & (b - 1)))
                }
            }
        }
    }
    z
}
fn emit(f: &Cover, h: usize, a: &V, param: Option<&Vector>, term: Option<&Vector>) -> V {
    let q = |v: &V, i| apply(v, |m| diff(m, i, term));
    let mut z = V::new();
    if h == 0 {
        for (m, n) in q(a, 31) {
            inc(&mut z, (1usize << 40) | m, n)
        }
    }
    let mut cache = Map::<Vec<usize>, V>::from([(vec![], a.clone())]);
    for (&(i, j), row) in &f.terms {
        for (&l, &n) in row {
            let (g, p) = &f.words[l];
            if *g != h {
                continue;
            }
            for r in 1..=p.len() {
                if !cache.contains_key(&p[..r]) {
                    let d = apply(&cache[&p[..r - 1]], |x| tr(x, p[r - 1], param));
                    cache.insert(p[..r].to_vec(), d);
                }
            }
            let u = q(&q(&cache[p], j), i);
            ax(&mut z, &u, n);
        }
    }
    z
}
