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
    fn rot(t: &T, e: usize, g: usize) -> T {
        let mut out = T::new();
        for (&(a, x), &c) in t {
            for i in 0..4 {
                if let Some((v, q)) = rs(a[i], e, g) {
                    let mut b = a;
                    b[i] = v;
                    put(&mut out, (b, x), c * q);
                }
            }
            for idx in 0..4 {
                if let Some((v, q)) = rs(x[idx], e, g) {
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
        for (kind, w) in sp {
            let l = eigen(w);
            let pre = project(&src0, l, &all);
            let pim = project(&src1, l, &all);
            let rd = |z: &T, sg: Q| {
                let mut p = T::new();
                add(&mut p, &rot(z, 0, 4), sg);
                add(&mut p, &rot(z, 0, 9), sg * Q::a(-2));
                p
            };
            let re = rd(&rd(&pre, I), -I);
            let im = rd(&rd(&pim, I), -I);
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
        assert_eq!(
            combined,
            (0..4)
                .flat_map(|i| (i + 1..4).map(move |j| {
                    let mut a = [6; 4];
                    a[i] = 2;
                    a[j] = 2;
                    ((a, [2, 3, 4, 6]), QC(Q::a(-2), O))
                }))
                .collect()
        );
        println!(
            "{}",
            json!({"schema":"p05-181545-boostminus3-casimir-pbw-v1","branches":branches,"literal_mark":"four outer ell slots and (ell wedge u)","boost_minus3_native_mark":(0..4).flat_map(|i|(i+1..4).map(move |j|{let mut a=[6;4];a[i]=2;a[j]=2;json!([a,[2,3,4,6],-2])})).collect::<Vec<_>>(),"deck_even_direct_counts":[1],"physical_reads":0})
        );
    }
}
fn main() {
    hook::go();
}
