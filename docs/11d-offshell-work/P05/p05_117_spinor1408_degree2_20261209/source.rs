#![allow(dead_code)]
mod frame {
    include!("../p05_117_spinor1408_input_20261209/check.rs");
    fn p_dot(a: usize) -> i32 {
        match a {
            1 => -2,
            6 => 1,
            _ => 0,
        }
    }
    fn p_spin(gs: &[M; 11], s: usize) -> V {
        let mut out = V::new();
        for (a, c) in [(1, 1), (6, -2)] {
            for (j, z) in col(&gs[a], s) {
                add(&mut out, (0, j), c * z);
            }
        }
        out
    }
    fn spin_t(gs: &[M; 11], t: &T) -> T {
        let mut out = T::new();
        for (&(a, b, s), &v) in t {
            for ((_, j), z) in p_spin(gs, s) {
                add(&mut out, (a, b, j), v * z);
            }
        }
        out
    }
    fn spin_v(gs: &[M; 11], t: &V) -> V {
        let mut out = V::new();
        for (&(a, s), &v) in t {
            for ((_, j), z) in p_spin(gs, s) {
                add(&mut out, (a, j), v * z);
            }
        }
        out
    }
    fn ip(t: &T) -> V {
        let mut out = V::new();
        for (&(a, b, s), &v) in t {
            add(&mut out, (b, s), v * p_dot(a));
            add(&mut out, (a, s), -v * p_dot(b));
        }
        out
    }
    fn map144(gs: &[M; 11], y: &V) -> T {
        let mut out = T::new();
        for (&(a, s), &v) in y {
            wedge(&mut out, 1, a, s, -9 * v);
            wedge(&mut out, 6, a, s, 18 * v);
        }
        for (&(a, s), &v) in &spin_v(gs, y) {
            for b in 0..11 {
                for (j, z) in col(&gs[D[b]], s) {
                    wedge(&mut out, b, a, j, v * z);
                }
            }
        }
        out
    }
    // Screen basis: slots 0..8 = E in archived normalized order;
    // slot 9 = n=k+2 ell, n^2=4. Spinor action and tensors stored ambient.
    fn screen() -> Vec<Vec<(usize, i32)>> {
        let mut s: Vec<_> = E.iter().copied().map(|a| vec![(a, 1)]).collect();
        s.push(vec![(1, 1), (6, 2)]);
        s
    }
    fn wedge_gamma4(gs: &[M; 11], v: &V) -> T {
        let screen = screen();
        let mut o = T::new();
        for (&(a, s), &c) in v {
            for (b, row) in screen.iter().enumerate() {
                let (dual, factor) = if b < 9 {
                    (E.iter().position(|x| *x == D[E[b]]).unwrap(), 4)
                } else {
                    (9, 1)
                };
                for &(u, d) in row {
                    for &(k, l) in &screen[dual] {
                        for (j, z) in col(&gs[k], s) {
                            wedge(&mut o, u, a, j, c * d * l * z * factor);
                        }
                    }
                }
            }
        }
        o
    }
    fn trace_wedge4(gs: &[M; 11], v: &V) -> V {
        let mut spinor = V::new();
        for (&(a, s), &c) in v {
            for (j, z) in col(&gs[a], s) {
                add(&mut spinor, (0, j), c * z);
            }
        }
        let sc = screen();
        let mut o = V::new();
        for (b, row) in sc.iter().enumerate() {
            let (dual, factor) = if b < 9 {
                (E.iter().position(|x| *x == D[E[b]]).unwrap(), 4)
            } else {
                (9, 1)
            };
            for &(u, d) in row {
                for &(k, l) in &sc[dual] {
                    for (&(_, s), &c) in &spinor {
                        for (j, z) in col(&gs[k], s) {
                            add(&mut o, (u, j), c * d * l * z * factor);
                        }
                    }
                }
            }
        }
        o
    }
    fn project2304(gs: &[M; 11], t: &T) -> T {
        let v = tau(gs, t);
        let mut o: T = t.iter().map(|(&k, &c)| (k, 2304 * c)).collect();
        for (k, c) in wedge_gamma4(gs, &v) {
            add(&mut o, k, -72 * c);
        }
        for (k, c) in wedge_gamma4(gs, &trace_wedge4(gs, &v)) {
            add(&mut o, k, c);
        }
        assert!(ip(&o).is_empty());
        assert!(tau(gs, &o).is_empty());
        o
    }
    fn insert(gs: &[M; 11], abc: [usize; 3], v: &V) -> T {
        let sc = screen();
        let mut t = T::new();
        for i in 0..3 {
            for (&(a, s), &c) in v {
                for &(k, l) in &sc[abc[i]] {
                    for &(x, u) in &sc[abc[(i + 1) % 3]] {
                        for &(y, w) in &sc[abc[(i + 2) % 3]] {
                            wedge(&mut t, x, y, s, c * l * u * w * g(a, k));
                        }
                    }
                }
            }
        }
        project2304(gs, &t)
    }
    fn compact128_times28(gs: &[M; 11], t: &T) -> T {
        let dot = |a| match a {
            1 => 2,
            6 => 1,
            _ => 0,
        };
        let mut v = V::new();
        for (&(a, b, s), &c) in t {
            add(&mut v, (b, s), dot(a) * c);
            add(&mut v, (a, s), -dot(b) * c);
        }
        assert!(v.keys().all(|(a, _)| E.contains(a)));
        let mut o = T::new();
        for (&(a, s), &c) in &v {
            wedge(&mut o, 1, a, s, 7 * c);
            wedge(&mut o, 6, a, s, 14 * c);
            for (n, z) in [(1, 1), (6, 2)] {
                for (j, q) in col(&gs[n], s) {
                    for b in E {
                        for (k, f) in col(&gs[D[b]], j) {
                            wedge(&mut o, b, a, k, -c * z * q * f);
                        }
                    }
                }
            }
        }
        assert!(tau(gs, &o).is_empty());
        o
    }
    fn native(gs: &[M; 11], y: &V, path: &str) {
        use std::io::Write;
        let eta = [1, 1, -1, 1, -1, 1, -1, 1, -1, 4];
        let mut f = vec![vec![(0, 2)]];
        for a in 2..=5 {
            f.push(vec![(a, 1), (D[a], 2)]);
            f.push(vec![(a, 1), (D[a], -2)]);
        }
        f.push(vec![(1, 2), (6, 4)]);
        for a in 0..10 {
            for b in 0..10 {
                let v: i32 = f[a]
                    .iter()
                    .flat_map(|&(x, c)| f[b].iter().map(move |&(z, d)| c * d * g(x, z)))
                    .sum();
                assert_eq!(v, if a == b { 4 * eta[a] } else { 0 });
            }
        }
        let mut source = BTreeMap::new();
        for a in 0..10 {
            for b in a + 1..10 {
                for c in b + 1..10 {
                    let abc = [a, b, c];
                    let mut t = T::new();
                    for i in 0..3 {
                        for (&(u, s), &q) in y {
                            for &(v, vv) in &f[abc[i]] {
                                for &(x, xx) in &f[abc[(i + 1) % 3]] {
                                    for &(z, zz) in &f[abc[(i + 2) % 3]] {
                                        wedge(
                                            &mut t,
                                            x,
                                            z,
                                            s,
                                            q * vv * xx * zz * g(u, v) * 4
                                                / (eta[a] * eta[b] * eta[c]),
                                        );
                                    }
                                }
                            }
                        }
                    }
                    let z = project2304(gs, &t);
                    assert!(source.insert((1 << a) | (1 << b) | (1 << c), z).is_none());
                }
            }
        }
        let mut out: BTreeMap<u32, (T, T)> = BTreeMap::new();
        let tab = fs::read_to_string(path).unwrap();
        assert_eq!(tab.lines().count(), 961);
        for l in tab.lines().skip(1) {
            let x: Vec<i32> = l.split('\t').map(|v| v.parse().unwrap()).collect();
            let (dst_r, dst_i) = out.entry(x[1] as u32).or_default();
            assert_eq!(8 % x[4], 0);
            for (&k, &v) in &source[&x[0]] {
                add(dst_r, k, v * x[2] * (8 / x[4]));
                add(dst_i, k, v * x[3] * (8 / x[4]));
            }
        }
        let stdout = std::io::stdout();
        let mut stream = stdout.lock();
        writeln!(
            stream,
            "chirality\tcompact_dim\tpair_mask\ta\tb\tspin\treal_num\tc_num\tdenominator"
        )
        .unwrap();
        for (pair, (r, i)) in out {
            let sr = spin_t(gs, &r);
            let si = spin_t(gs, &i);
            for sign in [-1, 1] {
                // Multiply (r+i*c) by (−2 + sign*c*Γp), including phi sign.
                let mut rr: T = r.iter().map(|(&k, &v)| (k, -2 * v)).collect();
                let mut ii: T = i.iter().map(|(&k, &v)| (k, -2 * v)).collect();
                for (&k, &v) in &si {
                    add(&mut rr, k, -sign * v);
                }
                for (&k, &v) in &sr {
                    add(&mut ii, k, sign * v);
                }
                for (x, d) in [(&rr, "real"), (&ii, "imag")] {
                    assert!(tau(gs, x).is_empty(), "{}", d);
                    assert!(ip(x).is_empty(), "{}", d);
                }
                assert_eq!(
                    spin_t(gs, &rr),
                    ii.iter().map(|(&k, &v)| (k, -2 * sign * v)).collect()
                );
                assert_eq!(
                    spin_t(gs, &ii),
                    rr.iter().map(|(&k, &v)| (k, 2 * sign * v)).collect()
                );
                let cr = compact128_times28(gs, &rr);
                let ci = compact128_times28(gs, &ii);
                let mut dr: T = rr.iter().map(|(&k, &v)| (k, 28 * v)).collect();
                let mut di: T = ii.iter().map(|(&k, &v)| (k, 28 * v)).collect();
                for (&k, &v) in &cr {
                    add(&mut dr, k, -v);
                }
                for (&k, &v) in &ci {
                    add(&mut di, k, -v);
                }
                assert!(dr
                    .keys()
                    .chain(di.keys())
                    .all(|(a, b, _)| E.contains(a) && E.contains(b)));
                for (dim, ar, ai) in [(128, cr, ci), (432, dr, di)] {
                    let keys: std::collections::BTreeSet<_> = ar.keys().chain(ai.keys()).collect();
                    for &(a, b, s) in keys {
                        let r = ar.get(&(a, b, s)).copied().unwrap_or(0);
                        let i = ai.get(&(a, b, s)).copied().unwrap_or(0);
                        writeln!(
                            stream,
                            "{sign}\t{dim}\t{pair}\t{a}\t{b}\t{s}\t{r}\t{i}\t{}",
                            32i64 * 2304 * 8 * 4 * 8 * 28
                        )
                        .unwrap();
                    }
                }
            }
        }
    }
    pub fn check() {
        let raw = fs::read(std::env::args().nth(1).unwrap()).unwrap();
        assert_eq!(&raw[..8], b"SQPGATE1");
        let mut gs = [[[0; 32]; 32]; 11];
        for a in 0..11 {
            for j in 0..32 {
                for i in 0..32 {
                    let p = 72 + 2 * (a * 1024 + j * 32 + i);
                    gs[a][i][j] = i32::from(i16::from_le_bytes([raw[p], raw[p + 1]]))
                        * if (1..=5).contains(&a) { 2 } else { 1 };
                }
            }
        }
        // Signed reference R=2v*, in normalized vector slots.
        let r = T::from([((2, 6, 15), -1)]);
        assert!(tau(&gs, &r).is_empty());
        assert_eq!(det(&gs, &r), V::from([((2, 31), 2)]));
        let y = ip(&r);
        if let Some(path) = std::env::args().nth(2) {
            native(&gs, &y, &path);
            return;
        }
        let mut tested = 0;
        let mut support = 0;
        let mut entries = 0;
        for a in 0..10 {
            for b in a + 1..10 {
                for c in b + 1..10 {
                    let z = insert(&gs, [a, b, c], &y);
                    let zi = insert(&gs, [a, b, c], &spin_v(&gs, &y));
                    assert_eq!(spin_t(&gs, &z), zi);
                    tested += 1;
                    support += usize::from(!z.is_empty());
                    entries += z.len();
                }
            }
        }
        assert_eq!(tested, 120);
        assert!(support > 0);
        println!("operator insertion: {tested} screen probes, {support} nonzero, {entries} nonzero signed output terms; all commute with p chirality");
        let a = map144(&gs, &y);
        let mut b: T = r.iter().map(|(&k, &v)| (k, 32 * v)).collect();
        for (&k, &v) in &a {
            add(&mut b, k, -v);
        }
        let ai = map144(&gs, &spin_v(&gs, &y));
        let bi = spin_t(&gs, &b);
        assert_eq!(ip(&a), y.iter().map(|(&k, &v)| (k, 32 * v)).collect());
        assert_eq!(ip(&ai), ip(&spin_t(&gs, &a)));
        assert!(ip(&b).is_empty() && ip(&bi).is_empty());
        for x in [&a, &b, &ai, &bi] {
            assert!(!x.is_empty());
            assert!(tau(&gs, x).is_empty());
        }
        assert_eq!(
            map144(&gs, &spin_v(&gs, &spin_v(&gs, &y))),
            a.iter().map(|(&k, &v)| (k, -4 * v)).collect()
        );
        assert_eq!(
            spin_t(&gs, &bi),
            b.iter().map(|(&k, &v)| (k, -4 * v)).collect()
        );
        for (aa, bb) in [(2, 8), (3, 9), (4, 10), (5, 0)] {
            let m = spin(&gs, aa, bb);
            for x in [&r, &a, &b, &ai, &bi] {
                assert!(act_t(aa, bb, &m, x).is_empty());
            }
        }
        let deriv4 = |x: &T| {
            let mut z = act_t(3, 1, &spin(&gs, 3, 1), x);
            for (k, v) in act_t(3, 6, &spin(&gs, 3, 6), x) {
                add(&mut z, k, 2 * v);
            }
            z
        };
        assert_eq!(deriv4(&b), T::from([((2, 3, 15), 128)]));
        assert_eq!(deriv4(&bi), T::from([((2, 3, 31), 256)]));
        println!("PASS geometric 432 highest transport: 4 J_(a3,n) H±(128)=(a2 wedge a3)(lambda15 ∓ c lambda31)");
        for (name, x, xi) in [("144", &a, &ai), ("560", &b, &bi)] {
            // P±(v*) = (2 x ∓ i xi)/256, since R=2v* and x=32 Ptype R.
            println!("{name}-plus real/128 {x:?}; imaginary/256 negative {xi:?}");
            println!("{name}-minus real/128 {x:?}; imaginary/256 positive {xi:?}");
        }
        println!("PASS unit detector, exact gamma traces, momentum contraction, both chirality squares and compact highest equations");
    }
}
fn main() {
    frame::check();
}
