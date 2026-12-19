#![allow(dead_code)]
mod geo {
    include!("../p05_117_spinor1408_input_20261209/check.rs");
    type S = BTreeMap<usize, i64>;
    type U = BTreeMap<(usize, usize), i64>;
    type W = BTreeMap<(usize, usize, usize), i64>;
    const P: i64 = 65521;
    const C: i64 = 41224;
    const E10: [i64; 10] = [1, 1, -1, 1, -1, 1, -1, 1, -1, 4];
    fn md(x: i64) -> i64 {
        x.rem_euclid(P)
    }
    fn pow(a: i64, mut n: i64) -> i64 {
        let (mut a, mut v) = (md(a), 1);
        while n != 0 {
            if n & 1 == 1 {
                v = md(v * a);
            }
            a = md(a * a);
            n >>= 1;
        }
        v
    }
    fn inv(x: i64) -> i64 {
        assert_ne!(md(x), 0);
        pow(x, P - 2)
    }
    fn put<K: Ord + Copy>(o: &mut BTreeMap<K, i64>, k: K, x: i64) {
        let x = md(x + o.get(&k).copied().unwrap_or(0));
        if x == 0 {
            o.remove(&k);
        } else {
            o.insert(k, x);
        }
    }
    fn comb<K: Ord + Copy>(o: &mut BTreeMap<K, i64>, v: &BTreeMap<K, i64>, r: i64) {
        for (&k, &x) in v {
            put(o, k, r * x);
        }
    }
    fn sc<K: Ord + Copy>(v: &BTreeMap<K, i64>, r: i64) -> BTreeMap<K, i64> {
        let mut o = BTreeMap::new();
        comb(&mut o, v, r);
        o
    }
    fn wed(o: &mut W, a: usize, b: usize, s: usize, c: i64) {
        if a < b {
            put(o, (a, b, s), c);
        } else if a > b {
            put(o, (b, a, s), -c);
        }
    }
    fn trace(g: &[M], w: &W) -> U {
        let mut y = U::new();
        for (&(a, b, s), &c) in w {
            for (j, z) in col(&g[a], s) {
                put(&mut y, (b, j), c * i64::from(z));
            }
            for (j, z) in col(&g[b], s) {
                put(&mut y, (a, j), -c * i64::from(z));
            }
        }
        y
    }
    fn gtr(g: &[M], u: &U) -> S {
        let mut y = S::new();
        for (&(a, s), &c) in u {
            for (j, z) in col(&g[a], s) {
                put(&mut y, j, c * i64::from(z));
            }
        }
        y
    }
    fn sharp(g: &[M], s: &S) -> U {
        let mut u = U::new();
        for a in 0..10 {
            for (&v, &c) in s {
                for (j, z) in col(&g[a], v) {
                    put(&mut u, (a, j), md(c * inv(E10[a])) * i64::from(z));
                }
            }
        }
        u
    }
    fn jw(g: &[M], u: &U) -> W {
        let mut y = W::new();
        for (&(a, s), &c) in u {
            for b in 0..10 {
                for (j, z) in col(&g[b], s) {
                    wed(&mut y, b, a, j, md(c * inv(E10[b])) * i64::from(z));
                }
            }
        }
        y
    }
    fn p560(g: &[M], x: &W) -> W {
        let u = trace(g, x);
        let v = sharp(g, &gtr(g, &u));
        let mut z = x.clone();
        comb(&mut z, &jw(g, &u), -inv(8));
        comb(&mut z, &jw(g, &v), inv(144));
        assert!(trace(g, &z).is_empty());
        z
    }
    fn p144(g: &[M], x: &U) -> U {
        let mut z = x.clone();
        comb(&mut z, &sharp(g, &gtr(g, x)), -inv(10));
        assert!(gtr(g, &z).is_empty());
        z
    }
    fn cyc(m: u32) -> [(usize, usize, usize); 3] {
        let q: Vec<_> = (0..10).filter(|&i| m >> i & 1 == 1).collect();
        [(q[0], q[1], q[2]), (q[1], q[2], q[0]), (q[2], q[0], q[1])]
    }
    fn detg(m: u32) -> i64 {
        (0..10)
            .filter(|&a| m >> a & 1 == 1)
            .map(|a| E10[a])
            .product()
    }
    fn a(g: &[M], m: u32, w: &W) -> U {
        let mut v = U::new();
        for (i, j, k) in cyc(m) {
            for (&(b, c, s), &x) in w {
                if (j, k) == (b, c) {
                    put(&mut v, (i, s), x * E10[j] * E10[k]);
                }
                if (j, k) == (c, b) {
                    put(&mut v, (i, s), -x * E10[j] * E10[k]);
                }
            }
        }
        p144(g, &v)
    }
    fn b(g: &[M], m: u32, y: &U) -> W {
        let mut w = W::new();
        for (i, j, k) in cyc(m) {
            for (&(l, s), &x) in y {
                if i == l {
                    wed(&mut w, j, k, s, x * E10[i]);
                }
            }
        }
        p560(g, &w)
    }
    fn mplus(a: &M, b: &M, s: i32) -> M {
        std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + s * b[i][j]))
    }
    fn scale(a: &M, d: i32) -> M {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                assert_eq!(a[i][j] % d, 0);
                a[i][j] / d
            })
        })
    }
    fn gp_action(p: &M, x: &W) -> W {
        let mut z = W::new();
        for (&(a, b, s), &q) in x {
            for (j, k) in col(p, s) {
                put(&mut z, (a, b, j), q * i64::from(k));
            }
        }
        z
    }
    fn ambient(w: &W) -> W {
        let mut f = vec![vec![(0, 1)]];
        for a in 2..=5 {
            f.push(vec![(a, inv(2)), (D[a], 1)]);
            f.push(vec![(a, inv(2)), (D[a], -1)]);
        }
        f.push(vec![(1, 1), (6, 2)]);
        let mut z = W::new();
        for (&(a, b, s), &c) in w {
            for &(u, x) in &f[a] {
                for &(v, y) in &f[b] {
                    wed(&mut z, u, v, s, md(c * x) * y);
                }
            }
        }
        z
    }
    fn compact(g: &[M], x: &W) -> (W, W) {
        let mut cl = W::new();
        for (&(a, b, s), &q) in x {
            if b != 9 {
                continue;
            }
            // In ascending W basis i_n(e_a∧n)=-4e_a.
            wed(&mut cl, a, 9, s, q);
            for (j, k) in col(&g[9], s) {
                for u in 0..9 {
                    for (v, t) in col(&g[u], j) {
                        wed(&mut cl, u, a, v, md(q * i64::from(k * t)) * inv(7 * E10[u]));
                    }
                }
            }
        }
        let mut high = x.clone();
        comb(&mut high, &cl, -1);
        assert!(high.keys().all(|k| k.1 != 9));
        assert!(trace(g, &cl).is_empty() && trace(g, &high).is_empty());
        (ambient(&cl), ambient(&high))
    }
    fn full_bank(g: &[M], p: &M, pair: &BTreeMap<u32, Vec<(u32, i64)>>) {
        use std::io::Write;
        let mut out = std::io::BufWriter::new(std::io::stdout().lock());
        writeln!(
            out,
            "chirality\tcompact_dim\tcreator_mask\ta\tb\tspin\tcoefficient_mod_65521"
        )
        .unwrap();
        let x = p560(g, &W::from([((1, 9, 15), -inv(8)), ((2, 9, 15), -inv(8))]));
        for sign in [-1, 1] {
            let mut h = sc(&x, inv(2));
            comb(&mut h, &gp_action(p, &x), md(sign * inv(4 * C)));
            let log = W::from([
                ((0, 2, 31), md(2 * inv(128))),
                ((1, 2, 15), md(7 * inv(128))),
                ((2, 3, 27), md(2 * inv(128))),
                ((2, 4, 29), md(-2 * inv(128))),
                ((2, 5, 30), md(2 * inv(128))),
                ((2, 6, 15), md(-14 * inv(128))),
                ((0, 2, 15), md(sign * 4 * C * inv(256))),
                ((1, 2, 31), md(-sign * 14 * C * inv(256))),
                ((2, 3, 11), md(sign * 4 * C * inv(256))),
                ((2, 4, 13), md(-sign * 4 * C * inv(256))),
                ((2, 5, 14), md(sign * 4 * C * inv(256))),
                ((2, 6, 31), md(sign * 28 * C * inv(256))),
            ]);
            assert_eq!(ambient(&h), log);
            let first: BTreeMap<_, _> = pair
                .iter()
                .map(|(&j, terms)| {
                    let mut v = U::new();
                    for &(ma, c) in terms {
                        comb(&mut v, &a(g, ma, &h), c);
                    }
                    (j, v)
                })
                .collect();
            let mut bank: BTreeMap<u32, W> = BTreeMap::new();
            let mut contributes = 0;
            for (&left, l) in pair {
                for (&right, v) in &first {
                    if left & right != 0 || v.is_empty() {
                        continue;
                    }
                    let n = (0..16)
                        .filter(|&j| right >> j & 1 == 1)
                        .map(|j| (left >> (j + 1)).count_ones())
                        .sum::<u32>();
                    let s = if n % 2 == 0 { 1 } else { -1 };
                    let z = bank.entry(left | right).or_default();
                    for &(mb, cb) in l {
                        comb(z, &b(g, mb, v), cb * s);
                    }
                    contributes += 1;
                }
            }
            let mut masks = 0;
            let mut c128 = 0;
            let mut c432 = 0;
            for (mask, z) in bank {
                if z.is_empty() {
                    continue;
                }
                assert!(trace(g, &z).is_empty());
                assert_eq!(gp_action(p, &z), sc(&z, 2 * C * sign));
                masks += 1;
                let (lo, hi) = compact(g, &z);
                c128 += lo.len();
                c432 += hi.len();
                for (dim, v) in [(128, lo), (432, hi)] {
                    for ((a, b, s), c) in v {
                        writeln!(out, "{sign}\t{dim}\t{mask}\t{a}\t{b}\t{s}\t{c}").unwrap();
                    }
                }
            }
            eprintln!("epsilon {sign}: {contributes} ordered contributing pair products; {masks}/1820 nonzero creator masks; rows {c128}/{c432} (128/432)");
        }
    }
    pub fn check() {
        let args: Vec<_> = std::env::args().collect();
        let raw = fs::read(&args[1]).unwrap();
        assert_eq!(&raw[..8], b"SQPGATE1");
        let m: [M; 11] = std::array::from_fn(|a| {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let p = 72 + 2 * (a * 1024 + j * 32 + i);
                    2 * i32::from(i16::from_le_bytes([raw[p], raw[p + 1]]))
                })
            })
        });
        let mut g = vec![scale(&m[0], 2)];
        for a in 2..=5 {
            for sg in [1, -1] {
                g.push(scale(&mplus(&m[a], &m[a + 5], sg), 2));
            }
        }
        g.push(mplus(&m[1], &m[6], 1));
        let p = mplus(&m[1], &m[6], -1);
        let txt = fs::read_to_string(&args[2]).unwrap();
        assert_eq!(txt.lines().count(), 961);
        let mut pair: BTreeMap<u32, Vec<(u32, i64)>> = BTreeMap::new();
        for l in txt.lines().skip(1) {
            let z: Vec<i64> = l.split('\t').map(|x| x.parse().unwrap()).collect();
            assert_eq!(md((z[2] + C * z[3]) * inv(z[4])), z[5]);
            pair.entry(z[1] as u32)
                .or_default()
                .push((z[0] as u32, md(z[5] * inv(detg(z[0] as u32)))));
        }
        if args.get(3).is_some_and(|x| x == "full") {
            full_bank(&g, &p, &pair);
            return;
        }
        const KEYS: [u32; 4] = [15, 23, 39, 71];
        for sign in [1, -1] {
            let x = p560(&g, &W::from([((1, 3, 15), 1)]));
            let mut x0 = sc(&x, inv(2));
            comb(&mut x0, &gp_action(&p, &x), md(sign * inv(4 * C)));
            assert!(!x0.is_empty());
            assert_eq!(gp_action(&p, &x0), sc(&x0, 2 * C * sign));
            let mut found = false;
            for full in KEYS {
                let mut accum = W::new();
                for (&left, l) in &pair {
                    if left & full != left {
                        continue;
                    }
                    let r = full ^ left;
                    let sg = if (0..16)
                        .filter(|&j| r >> j & 1 == 1)
                        .map(|j| (left >> (j + 1)).count_ones())
                        .sum::<u32>()
                        % 2
                        == 0
                    {
                        1
                    } else {
                        -1
                    };
                    for &(ma, ca) in &pair[&r] {
                        let y = a(&g, ma, &x0);
                        for &(mb, cb) in l {
                            let z = b(&g, mb, &y);
                            comb(&mut accum, &z, md(ca * cb) * sg);
                        }
                    }
                }
                assert!(trace(&g, &accum).is_empty());
                assert_eq!(gp_action(&p, &accum), sc(&accum, 2 * C * sign));
                if let Some((key, value)) = accum.first_key_value() {
                    println!(
                        "epsilon {sign} mask {full} terms {} lex-first {:?} {}",
                        accum.len(),
                        key,
                        value
                    );
                    found = true;
                    break;
                }
            }
            assert!(found, "no nonzero control");
        }
    }
}
fn main() {
    geo::check();
}
