mod hook {
    #![allow(dead_code)]
    include!("../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    type A<const N: usize> = Map<[usize; N], Q>;
    type H<const N: usize> = Map<(usize, [usize; N]), Q>;
    type V = Map<usize, Q>;
    type T = Map<Key, Q>;
    type Words = Map<Vec<usize>, Q>;
    type Key = ([usize; 4], [usize; 4]);
    fn f(a: i128, b: i128) -> Q {
        Q::n(a, b)
    }
    fn wt((v, k): Key) -> W {
        std::array::from_fn(|i| v.iter().chain(k.iter()).map(|&q| vw(q)[i]).sum())
    }
    #[derive(Default)]
    struct PbH(Map<Key, (T, Words)>);
    impl PbH {
        fn put(&mut self, mut z: T, mut w: Words) -> bool {
            while let Some((&a, &v)) = z.first_key_value() {
                if let Some((t, q)) = self.0.get(&a) {
                    add(&mut z, t, -v);
                    addw(&mut w, q, -v);
                } else {
                    assert!(v.unit());
                    let r = I / v;
                    z.values_mut().for_each(|v| *v = *v * r);
                    w.values_mut().for_each(|v| *v = *v * r);
                    self.0.insert(a, (z, w));
                    return true;
                }
            }
            false
        }
        fn read(&self, mut v: T) -> Words {
            let mut w = Words::new();
            while let Some((&a, &x)) = v.first_key_value() {
                let (q, b) = self.0.get(&a).expect("split probe outside root span");
                add(&mut v, q, -x);
                addw(&mut w, b, x);
            }
            w
        }
    }
    fn solve(t: &T, h: &T) -> (Words, usize, usize) {
        let d: Set<_> = t.keys().copied().map(wt).collect();
        let w = wt(*h.first_key_value().unwrap().0);
        assert!(d.iter().all(|&x| below(w, x)));
        let mut queue = std::collections::VecDeque::from([(w, h.clone(), vec![])]);
        let mut piv = Map::<W, PbH>::new();
        let mut seen = 0;
        while let Some((w, x, word)) = queue.pop_front() {
            seen += 1;
            assert!(seen < 100_000);
            if !piv
                .entry(w)
                .or_default()
                .put(x.clone(), Words::from([(word.clone(), I)]))
            {
                continue;
            }
            for j in 0..5 {
                let v = act(&x, j, false);
                if let Some((&a, _)) = v.first_key_value() {
                    let w = wt(a);
                    assert!(v.keys().all(|&q| wt(q) == w));
                    if d.iter().any(|&q| below(w, q)) {
                        let mut c = word.clone();
                        c.push(j);
                        queue.push_back((w, v, c));
                    }
                }
            }
        }
        let mut by = Map::<W, T>::new();
        for (&k, &v) in t {
            put(by.entry(wt(k)).or_default(), k, v);
        }
        let mut out = Words::new();
        for (w, x) in by {
            addw(&mut out, &piv[&w].read(x), I);
        }
        let mut check = T::new();
        for (w, &c) in &out {
            let mut z = h.clone();
            for &i in w {
                z = act(&z, i, false);
            }
            add(&mut check, &z, c);
        }
        assert_eq!(&check, t);
        assert!(out.values().all(|q| q.1 % P != 0));
        (out, piv.values().map(|t| t.0.len()).sum(), seen)
    }
    fn bridge_hook() -> Vec<Map<usize, QC>> {
        let mut z = vec![];
        for i in 2..=5 {
            z.push(Map::from([(i, QC(I, O))]));
        }
        z.push(Map::from([
            (0, QC(I, O)),
            (1, QC(O, f(-1, 2))),
            (6, QC(O, -I)),
        ]));
        for i in 7..=10 {
            z.push(Map::from([(i, QC(I, O))]));
        }
        z.push(Map::from([
            (0, QC(f(1, 2), O)),
            (1, QC(O, f(1, 4))),
            (6, QC(O, f(1, 2))),
        ]));
        z.push(Map::from([(1, QC(I, O)), (6, QC(Q::a(-2), O))]));
        z
    }
    fn rot_in(
        t: &T,
        e: usize,
        g: usize,
        action: impl Fn(usize, usize, usize) -> Option<(usize, Q)>,
    ) -> T {
        let mut out = T::new();
        for (&(a, x), &c) in t {
            for i in 0..4 {
                if let Some((v, q)) = action(a[i], e, g) {
                    let mut b = a;
                    b[i] = v;
                    put(&mut out, (b, x), c * q);
                }
            }
            for idx in 0..4 {
                if let Some((v, q)) = action(x[idx], e, g) {
                    if v != x[idx] && x.contains(&v) {
                        continue;
                    }
                    let cross = x
                        .iter()
                        .filter(|&&i| i > v.min(x[idx]) && i < v.max(x[idx]))
                        .count();
                    let mut y = x;
                    y[idx] = v;
                    y.sort_unstable();
                    put(&mut out, (a, y), c * q * sign(cross as u32));
                }
            }
        }
        out
    }
    fn rot(t: &T, e: usize, g: usize) -> T {
        rot_in(t, e, g, rs)
    }
    fn act(t: &T, r: usize, up: bool) -> T {
        let (e, g) = root(r, up);
        rot(t, e, g)
    }
    fn cas(t: &T) -> T {
        let mut z = T::new();
        for a in 0..10 {
            for b in a + 1..10 {
                add(&mut z, &rot(&rot(t, dual(a), dual(b)), a, b), -I);
            }
        }
        z
    }
    fn eigen(w: W) -> i128 {
        let rho = [8, 6, 4, 2, 0];
        (0..5)
            .map(|i| i128::from(w[i] * (w[i] / 2 + rho[i])) / 2)
            .sum()
    }
    fn project(t: &T, l: i128, all: &[i128]) -> T {
        let mut z = t.clone();
        for &e in all {
            if l == e {
                continue;
            }
            let mut n = cas(&z);
            add(&mut n, &z, Q::a(-e));
            z = n.into_iter().map(|(k, x)| (k, x * f(1, l - e))).collect();
        }
        assert_eq!(cas(&z), z.iter().map(|(&k, &x)| (k, x * Q::a(l))).collect());
        z
    }
    fn highest(t: &T, weight: W) -> T {
        let first = wt(*t.first_key_value().unwrap().0);
        let mut z: T = t
            .iter()
            .filter(|(k, _)| wt(**k) == first)
            .map(|(&k, &x)| (k, x))
            .collect();
        for _ in 0..30 {
            if let Some(v) = (0..5).map(|r| act(&z, r, true)).find(|v| !v.is_empty()) {
                z = v;
            } else {
                assert!(z.keys().all(|&x| wt(x) == weight));
                assert_eq!(
                    cas(&z),
                    z.iter()
                        .map(|(&k, &x)| (k, x * Q::a(eigen(weight))))
                        .collect()
                );
                let q = *z.first_key_value().unwrap().1;
                z.values_mut().for_each(|x| *x = *x / q);
                return z;
            }
        }
        panic!("raise cap");
    }
    fn branch_roundtrip(t: &T, part: usize, bridge: &[Map<usize, QC>], out: &mut Map<Key, QC>) {
        for (&(a, k), &q) in t {
            let mut z = vec![(vec![], if part == 0 { QC(q, O) } else { QC(O, q) })];
            for i in a.into_iter().chain(k) {
                z = z
                    .into_iter()
                    .flat_map(|(keys, n)| {
                        bridge[i].iter().map(move |(&j, &x)| {
                            let mut keys = keys.clone();
                            keys.push(j);
                            (keys, n * x)
                        })
                    })
                    .collect();
            }
            for (v, x) in z {
                let mut h: [usize; 4] = v[4..].try_into().unwrap();
                if h.iter().collect::<Set<_>>().len() != 4 {
                    continue;
                }
                let inv = (0..4)
                    .flat_map(|i| (i + 1..4).map(move |j| (i, j)))
                    .filter(|&(i, j)| h[i] > h[j])
                    .count();
                h.sort_unstable();
                pc(
                    out,
                    ([v[0], v[1], v[2], v[3]], h),
                    x * QC(sign(inv as u32), O),
                );
            }
        }
    }
    pub fn go() {
        // ell=(n-p)/4 and n=c(X5-2Y5) in the inherited exact bridge.
        let ell = [
            (4, QC(O, f(1, 4))),
            (9, QC(O, f(-1, 2))),
            (10, QC(f(-1, 4), O)),
        ];
        let mut src = Map::new();
        for &(a, x) in &ell {
            for &(b, y) in &ell {
                for &(c, w) in &ell {
                    for &(v0, q0) in &ell {
                        for &(k, z) in &ell {
                            pc(
                                &mut src,
                                ([a, b, c, v0], [0, 1, 2, k]),
                                x * y * z * w * q0 * QC(-I, O),
                            );
                        }
                    }
                }
            }
        }
        let source_t = |p| {
            src.iter()
                .filter_map(|(&k, &QC(a, b))| {
                    let c = if p == 0 { a } else { b };
                    if c == O { None } else { Some((k, c)) }
                })
                .collect::<T>()
        };
        let src0 = source_t(0);
        let src1 = source_t(1);
        let sp = [
            (120, [2, 2, 2, 0, 0]),
            (210, [2, 2, 2, 2, 0]),
            (945, [4, 2, 2, 0, 0]),
            (1728, [4, 2, 2, 2, 0]),
            (4312, [6, 2, 2, 0, 0]),
            (8085, [6, 2, 2, 2, 0]),
            (14784, [8, 2, 2, 0, 0]),
            (28160, [8, 2, 2, 2, 0]),
            (42120, [10, 2, 2, 0, 0]),
            (81081, [10, 2, 2, 2, 0]),
        ];
        let all: Vec<_> = sp.iter().map(|(_, w)| eigen(*w)).collect();
        let key = ([0, 0, 0, 0], [0, 1, 2, 3]);
        let test = T::from([(key, I)]);
        assert_eq!(cas(&test), T::from([(key, Q::a(eigen(wt(key))))]));
        assert_eq!(all.iter().collect::<Set<_>>().len(), 10);
        let bridge = bridge_hook();
        let mut combined = Map::new();
        let mut branches = vec![];
        let lite = std::env::var_os("P05_LITE").is_some();
        if lite {
            let rd = |z: &T, sg: Q| {
                let mut v = T::new();
                add(&mut v, &rot(z, 5, 4), sg);
                add(&mut v, &rot(z, 5, 9), sg * Q::a(-2));
                v
            };
            branch_roundtrip(&rd(&src1, -I), 0, &bridge, &mut combined);
            branch_roundtrip(&rd(&src0, I), 1, &bridge, &mut combined);
        }
        for (kind, w) in sp {
            if lite {
                break;
            }
            let l = eigen(w);
            let pre = project(&src0, l, &all);
            let pim = project(&src1, l, &all);
            let rd = |z: &T, sg: Q| {
                let mut p = T::new();
                add(&mut p, &rot(z, 5, 4), sg);
                add(&mut p, &rot(z, 5, 9), sg * Q::a(-2));
                p
            };
            let re = rd(&pim, -I);
            let im = rd(&pre, I);
            assert!(!pre.is_empty() || !pim.is_empty());
            let h = highest(if !pre.is_empty() { &pre } else { &pim }, w);
            let mut words = Map::<Vec<usize>, QC>::new();
            let mut visits = 0;
            let mut pivots = 0;
            for (part, t) in [re, im].into_iter().enumerate() {
                if !t.is_empty() {
                    let (a, b, c) = solve(&t, &h);
                    visits += c;
                    pivots += b;
                    for (word, q) in a {
                        pc(
                            &mut words,
                            word,
                            if part == 0 { QC(q, O) } else { QC(O, q) },
                        );
                    }
                    branch_roundtrip(&t, part, &bridge, &mut combined);
                }
            }
            assert!(words.values().all(|x| x.0.1 % P != 0 && x.1.1 % P != 0));
            branches.push(json!({"kind":kind,"doubled_highest_weight":w,"casimir":l,"highest":h.iter().map(|(k,&q)|json!([k,QC(q,O).ser()])).collect::<Vec<_>>(),"lowering_words":words.iter().map(|(k,q)|json!([k,[(q.0.0*q.1.1).to_string(),(q.1.0*q.0.1).to_string(),(q.0.1*q.1.1).to_string()]])).collect::<Vec<_>>(),"pbw_pivots":pivots,"pbw_visited":visits}));
        }
        let mut target = (0..4)
            .map(|i| {
                let mut a = [6; 4];
                a[i] = 7;
                ((a, [2, 3, 4, 6]), QC(-I, O))
            })
            .collect::<Map<Key, QC>>();
        pc(&mut target, ([6; 4], [2, 3, 4, 7]), QC(-I, O));
        pc(&mut target, ([6; 4], [1, 3, 4, 6]), QC(I, O));
        assert_eq!(combined, target);
        let tr = [0usize, 2, 3, 4, 5, 7, 8, 9, 10];
        let dual9 = |i: usize| match i {
            0 => 0,
            2..=5 => i + 5,
            7..=10 => i - 5,
            _ => panic!("not transverse"),
        };
        let rs9 = |v, e, f| {
            if v == dual9(f) {
                Some((e, I))
            } else if v == dual9(e) {
                Some((f, -I))
            } else {
                None
            }
        };
        let c9 = |z: &T| {
            let mut o = T::new();
            for (i, &a) in tr.iter().enumerate() {
                for &b in &tr[i + 1..] {
                    add(
                        &mut o,
                        &rot_in(&rot_in(z, dual9(a), dual9(b), rs9), a, b, rs9),
                        -I,
                    );
                }
            }
            o
        };
        let compact = [(36, 14), (126, 20), (594, 28)];
        let mut c9_sum = Map::new();
        let mut compact_receipt = vec![];
        for (dim, v) in compact {
            let mut z: T = target
                .iter()
                .filter(|(_, x)| x.0 != O)
                .map(|(k, x)| {
                    assert_eq!(x.1, O);
                    (*k, x.0)
                })
                .collect();
            for (_, w) in compact {
                if v == w {
                    continue;
                }
                let mut q = c9(&z);
                add(&mut q, &z, Q::a(-w));
                z = q.into_iter().map(|(k, x)| (k, x * f(1, v - w))).collect();
            }
            assert_eq!(c9(&z), z.iter().map(|(k, x)| (*k, *x * Q::a(v))).collect());
            compact_receipt.push(json!({"dim":dim,"casimir":v,"nonzero":!z.is_empty(),"terms":z.iter().map(|(k,x)|json!([k,x.ser()])).collect::<Vec<_>>()}));
            for (k, x) in z {
                pc(&mut c9_sum, k, QC(x, O));
            }
        }
        assert_eq!(c9_sum, target);
        println!(
            "{}",
            json!({"schema":"p05-181545-rotated-boostminus4-casimir-pbw-v1","branches":branches,"literal_mark":"four outer ell slots and (ell wedge u)","boost_minus4_native_mark":target.iter().map(|(k,q)|json!([k,q.ser()])).collect::<Vec<_>>(),"deck_even_direct_counts":[0,2],"compact_projections":compact_receipt,"physical_reads":0})
        );
    }
}
fn main() {
    hook::go();
}
