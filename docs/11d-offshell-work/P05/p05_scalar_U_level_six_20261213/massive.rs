#[allow(dead_code)]
mod b {
    include!("marker.rs");
    fn dimension(a: W) -> C {
        let num = |x: W| {
            let mut n = 1;
            for i in 0..5 {
                for j in 0..i {
                    n *= C::from(x[j] * x[j] - x[i] * x[i]);
                }
            }
            n
        };
        let r = [8, 6, 4, 2, 0];
        let t = num(plus(a, r));
        assert_eq!(t % num(r), 0);
        t / num(r)
    }
    fn osc() -> Vec<u32> {
        (0..32u32).filter(|i| i.count_ones() % 2 == 0).collect()
    }
    fn highs() -> BTreeMap<W, Vec<Word>> {
        let mut a = BTreeMap::<W, Vec<Word>>::new();
        let c = osc();
        'word: for x in 0..65536u32 {
            let mut w = [0; 5];
            for j in each(x) {
                let s = c[j as usize];
                w = plus(w, wt(s));
                for i in 0..5 {
                    let t = if i < 4 && s >> i & 3 == 2 {
                        s - (1 << i)
                    } else if i == 4 && s >> 3 == 0 {
                        s + 24
                    } else {
                        continue;
                    };
                    if x >> c.binary_search(&t).unwrap() & 1 == 0 {
                        continue 'word;
                    }
                }
            }
            a.entry(w).or_default().push(x);
        }
        println!(
            "highest {} types, {} vectors, represented {}",
            a.len(),
            a.values().map(Vec::len).sum::<usize>(),
            a.iter()
                .map(|(&w, x)| dimension(w) * x.len() as C)
                .sum::<C>()
        );
        a
    }
    fn refl(v: &V, i: u32) -> V {
        let mut z = V::new();
        for (&m, &x) in v {
            let mut n = 0;
            let mut k = x;
            for j in each(m) {
                let y = if i == 4 {
                    if j & 16 != 0 {
                        k = -k;
                    }
                    j ^ 16
                } else {
                    match j >> i & 3 {
                        1 => {
                            k = -k;
                            j + (1 << i)
                        }
                        2 => j - (1 << i),
                        _ => j,
                    }
                };
                k *= sign(n, y) * if n.count_ones() % 2 == 1 { -1 } else { 1 };
                n |= 1 << y;
            }
            z.insert(n, k);
        }
        z
    }
    fn orbit() -> Vec<[V; 2]> {
        let mut h = hw(6, L);
        let b = h.pop().unwrap();
        let mut out = vec![[h.pop().unwrap(), b]];
        let mut seen = std::collections::BTreeSet::from([L]);
        let mut weights = vec![L];
        let mut at = 0;
        while at < out.len() {
            for i in 0..5 {
                let mut w = weights[at];
                if i == 4 {
                    w[4] *= -1;
                } else {
                    w.swap(i, i + 1);
                }
                if seen.insert(w) {
                    weights.push(w);
                    out.push(out[at].each_ref().map(|v| refl(v, i as u32)));
                }
            }
            at += 1;
        }
        assert_eq!(out.len(), 320);
        out
    }
    fn gram(j: u32) -> C {
        if (j & 10).count_ones() % 2 == 0 {
            1
        } else {
            -1
        }
    }
    fn apply(m: Word, mut x: Word) -> (Word, C) {
        let mut r = 1;
        let mut y = m;
        for s in 0..32u32 {
            if y >> s & 1 == 0 {
                continue;
            }
            let low = s.min(31 - s);
            let b = 1 << low;
            if y >> (31 - s) & 1 != 0 {
                let n = 31 - s;
                let between = y & ((1 << n) - 1) & !((1u32 << (s + 1)) - 1);
                if between.count_ones() % 2 == 1 {
                    r = -r;
                }
                r *= gram(s)
                    * if (x & b == 0) == (s.count_ones() % 2 == 0) {
                        1
                    } else {
                        -1
                    };
                y ^= 1 << n;
            } else {
                let create = s.count_ones() % 2 == 0;
                if (x & b == 0) != create {
                    return (0, 0);
                }
                r *= sign(x, low) * if create { 1 } else { 2 * gram(s) };
                x ^= b;
            }
        }
        // Action above runs little labels first, hence reversed word, including each paired wedge.
        (x, r)
    }
    fn convert(x: Word) -> Word {
        let c = osc();
        each(x)
            .map(|i| {
                let s = c[i as usize];
                1 << s.min(31 - s)
            })
            .sum()
    }
    fn rank(data: &[[V; 2]], xs: &[Word]) -> Vec<Vec<C>> {
        let mut piv = Vec::<Vec<C>>::new();
        for h in data {
            let mut tab = BTreeMap::new();
            for (j, &x) in xs.iter().enumerate() {
                let x = convert(x);
                for i in 0..2 {
                    for (&m, &k) in &h[i] {
                        let (y, c) = apply(m, x);
                        if c != 0 {
                            tab.entry(y).or_insert_with(|| vec![0; 2 * xs.len()])[2 * j + i] +=
                                c * k;
                        }
                    }
                }
            }
            for mut v in tab.into_values() {
                for p in &piv {
                    let i = p.iter().position(|&k| k != 0).unwrap();
                    let a = v[i];
                    let b = p[i];
                    for (k, &p) in v.iter_mut().zip(p) {
                        *k = *k * b - p * a;
                    }
                    let g = v.iter().fold(0, |s, &x| gcd(s, x)).max(1);
                    for k in &mut v {
                        *k /= g;
                    }
                }
                if v.iter().any(|&n| n != 0) {
                    piv.push(v);
                    if piv.len() == 2 * xs.len() {
                        return piv;
                    }
                }
            }
        }
        piv
    }
    include!("closure.inc.rs");
    pub fn run() {
        let data = orbit();
        exhaustive(1, -4, &[27030]);
        exhaustive(0, 1, &[0, 65535]);
        for (w, x) in highs() {
            let p = rank(&data, &x);
            if p.len() < x.len() * 2 {
                println!("missing {w:?} {} of {}: {p:?}", p.len(), x.len() * 2);
            }
        }
    }
}
fn main() {
    b::run()
}
