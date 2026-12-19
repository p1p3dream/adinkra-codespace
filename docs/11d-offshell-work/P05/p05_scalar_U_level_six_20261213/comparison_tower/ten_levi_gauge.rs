include!("../minimal_tower/edge641/nucleus.inc");
type Map<K> = std::collections::BTreeMap<K, i128>;
fn im(g: G, x: usize) -> (usize, i128) {
    (g[x].unsigned_abs() as usize - 1, g[x].signum() as i128)
}
type C = Map<[usize; 3]>;
type B = Map<(usize, u32)>;
fn put<K: Ord + Copy>(r: &mut Map<K>, k: K, v: i128) {
    if v != 0 {
        let x = r.entry(k).or_default();
        *x += v;
        if *x == 0 {
            r.remove(&k);
        }
    }
}
fn lc(g: &[G], a: &B, s: i128) -> B {
    let mut b = B::new();
    for (&(q, f), &x) in a {
        put(&mut b, (q, f), -s * x);
        for i in 0..9 {
            if f >> i & 1 == 0 {
                continue;
            }
            let h = f ^ (1 << i);
            let (r, d) = im(g[i], q);
            for j in 0..9 {
                if h >> j & 1 == 0 {
                    let (p, e) = im(g[j], r);
                    put(
                        &mut b,
                        (p, h | (1 << j)),
                        x * d * e * (sign(f, i) * sign(h, j)) as i128,
                    );
                }
            }
        }
    }
    b
}
fn pair(a: G, u: usize, v: usize) -> i128 {
    let (w, d) = im(a, v);
    if w == u {
        d
    } else {
        0
    }
}
fn odd(m: u32) -> i128 {
    if m.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn blade(g: &[G], mask: u32) -> G {
    (0..9)
        .filter(|i| mask >> i & 1 != 0)
        .fold(eye(), |a, i| mul(a, g[i]))
}
fn frame(g: &[G]) -> Map<u32> {
    unreachable!()
}
fn trios(g: &[G]) -> std::collections::BTreeMap<u32, C> {
    let mut out = std::collections::BTreeMap::new();
    for i in 0..9 {
        for j in 0..9 {
            if i == j {
                continue;
            }
            let gg = mul(g[i], g[j]);
            for u in 0..16 {
                let (v, d) = im(gg, u);
                if v >= u {
                    continue;
                }
                for l in 0..16 {
                    let (w, e) = im(g[j], l);
                    if w == u || w == v {
                        continue;
                    }
                    let h = (1 << v) | (1 << u);
                    let f = h | (1 << w);
                    for a in 0..16 {
                        let (b, y) = im(g[i], a);
                        let mut ix = [a, b, l];
                        ix.sort();
                        put(
                            out.entry(f).or_insert_with(C::new),
                            ix,
                            d * e * y * sign(h, w) as i128,
                        );
                    }
                }
            }
        }
    }
    out.retain(|_, r| !r.is_empty());
    for r in out.values() {
        let mut tr = Map::new();
        for (&[a, b, c], &x) in r {
            if a == b {
                put(&mut tr, c, x)
            }
            if c == b {
                put(&mut tr, a, x)
            }
            if a == c {
                put(&mut tr, a, x)
            }
        }
        assert!(tr.is_empty())
    }
    out
}
fn coeff(
    g: &[G],
    w: &std::collections::BTreeMap<u32, C>,
    v: &B,
    h: u32,
) -> std::collections::BTreeMap<usize, C> {
    let mut out = std::collections::BTreeMap::new();
    for (&(q, t), &x) in v {
        let b = blade(g, t);
        for i in 0..16 {
            if h >> i & 1 != 0 {
                continue;
            }
            let (j, e) = im(b, i);
            if j >= i || h >> j & 1 != 0 {
                continue;
            }
            let m = h | (1 << i) | (1 << j);
            if let Some(c) = w.get(&(65535 ^ m)) {
                let k = x * e * (sign(h, j) * sign(h, i)) as i128 * odd(m & 0xaaaa);
                for (&ix, &y) in c {
                    put(out.entry(q).or_insert_with(C::new), ix, k * y)
                }
            }
        }
    }
    out.retain(|_, r| !r.is_empty());
    out
}
fn gcdx(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        let x = a % b;
        a = b;
        b = x
    }
    a.abs()
}
struct Solve {
    p: Map2,
    n: usize,
}
type Map2 = std::collections::BTreeMap<usize, Map<usize>>;
fn tidy(r: &mut Map<usize>) {
    let d = r.values().copied().fold(0, gcdx);
    if d > 1 {
        for x in r.values_mut() {
            *x /= d
        }
    }
}
impl Solve {
    fn add(&mut self, mut r: Map<usize>) {
        while let Some((&i, &x)) = r.first_key_value() {
            assert_ne!(i, usize::MAX, "inconsistent");
            if let Some(s) = self.p.get(&i) {
                let d = s[&i];
                let c = gcdx(x, d);
                for y in r.values_mut() {
                    *y *= d / c
                }
                for (&j, &y) in s {
                    put(&mut r, j, -y * (x / c));
                }
                self.n += s.len();
                assert!(self.n < 200000000);
                tidy(&mut r);
            } else {
                self.p.insert(i, r);
                break;
            }
        }
    }
    fn get(&self) -> (Map<usize>, i128) {
        let mut z = Map::new();
        let mut d = 1;
        for (&i, r) in self.p.iter().rev() {
            let x = r.get(&usize::MAX).copied().unwrap_or(0) * d
                - r.iter()
                    .filter(|(&j, _)| j != usize::MAX)
                    .map(|(j, y)| z.get(j).copied().unwrap_or(0) * y)
                    .sum::<i128>();
            let q = r[&i];
            let e = q.abs() / gcdx(x, q);
            if e > 1 {
                d *= e;
                for v in z.values_mut() {
                    *v *= e
                }
            }
            put(&mut z, i, x * e / q);
        }
        (z, d)
    }
}
fn id(a: usize, b: usize, c: usize) -> usize {
    (a * 16 + b) * 16 + c
}
fn main() {
    let g = gamma();
    let w = trios(&g);
    assert_eq!(w.len(), 560);
    let mut v = B::from([((0, 7), 1)]);
    for i in [21, 12] {
        v = lc(&g, &v, i)
    }
    assert!(!v.is_empty());
    assert!(lc(&g, &lc(&g, &v, 0), 5).is_empty());
    println!("omega {} marker {}", w.len(), v.len());
    let mut bank = std::collections::BTreeMap::new();
    for m in 0u32..65536 {
        if m.count_ones() == 11 {
            let y = coeff(&g, &w, &v, m);
            if !y.is_empty() {
                bank.insert(m, y);
            }
        }
    }
    println!("nonempty {}", bank.len());
    let mut best = None;
    for (&m, r) in &bank {
        let mut diag = Map::new();
        for (&q, z) in r {
            for (&ix, &x) in z {
                for j in 0..3 {
                    if ix[j] == q {
                        put(
                            &mut diag,
                            (
                                ix[(j + 1) % 3].min(ix[(j + 2) % 3]),
                                ix[(j + 1) % 3].max(ix[(j + 2) % 3]),
                            ),
                            x,
                        );
                    }
                }
            }
        }
        if !diag.is_empty() {
            best = Some((m, diag));
            break;
        }
    }
    let (m, diag) = best.expect("no direct trace");
    println!("mask {m}: {diag:?}");
    let mut other = Map::new();
    let mut den = 1i128;
    for r in 0..16 {
        if m >> r & 1 != 0 {
            continue;
        }
        let h = m | (1 << r);
        let mut sys = Solve {
            p: Map2::new(),
            n: 0,
        };
        for j in 0..9 {
            let mut rows = std::collections::BTreeMap::<[usize; 3], Map<usize>>::new();
            for a in 0..16 {
                for b in a..16 {
                    for c in 0..16 {
                        let (l, s) = im(g[j], c);
                        let mut ix = [a, b, l];
                        ix.sort();
                        put(rows.entry(ix).or_default(), id(a, b, c), s);
                    }
                }
            }
            for l in 0..16 {
                if h >> l & 1 != 0 {
                    if let Some(f) = bank.get(&(h ^ (1 << l))) {
                        for (&q, z) in f {
                            let d = pair(g[j], l, q) * sign(h, l) as i128;
                            for (&ix, &x) in z {
                                put(rows.entry(ix).or_default(), usize::MAX, -d * x)
                            }
                        }
                    }
                }
            }
            for row in rows.into_values() {
                sys.add(row)
            }
        }
        println!("h {h} raising rank {}", sys.p.len());
        for c in 0..16 {
            sys.add((0..16).map(|a| (id(a, a, c), 1)).collect());
        }
        for j in 0..9 {
            for a in 0..16 {
                let mut row = Map::new();
                for b in 0..16 {
                    let (c, s) = im(g[j], b);
                    put(
                        &mut row,
                        id(a.min(b), a.max(b), c),
                        if a == b { 2 * s } else { s },
                    );
                }
                sys.add(row)
            }
        }
        assert_eq!(sys.p.len(), 2176);
        let (z, d) = sys.get();
        println!(
            "solved {} nonzero, denominator {d} visits {}",
            z.len(),
            sys.n
        );
        let e = d / gcdx(d, den);
        den *= e;
        for y in other.values_mut() {
            *y *= e;
        }
        for a in 0..16 {
            for b in a..16 {
                if let Some(&x) = z.get(&id(a, b, r)) {
                    put(&mut other, (a, b), -sign(m, r) as i128 * x * (den / d));
                }
            }
        }
    }
    println!("correction {other:?}/{den}");
    for (k, x) in diag {
        put(&mut other, k, x * den)
    }
    println!("gauge {other:?}/{den}");
}
