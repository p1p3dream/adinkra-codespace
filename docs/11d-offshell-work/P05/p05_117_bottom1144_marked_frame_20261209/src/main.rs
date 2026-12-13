mod marked {
    #![allow(dead_code)]
    include!("../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    type T = Map<[usize; 4], Q>;
    type L = Map<usize, Q>;
    type B = Map<[usize; 2], Q>;
    type Words = Map<Vec<usize>, Q>;
    fn bivec(x: &L, y: &L) -> B {
        let mut o = B::new();
        for (&a, &c) in x {
            for (&b, &d) in y {
                if let Some((a, b, s)) = wedge(a, b) {
                    put(&mut o, [a, b], c * d * s);
                }
            }
        }
        o
    }
    fn bs(x: &B, y: &B) -> T {
        let mut z = T::new();
        for (&[a, b], &c) in x {
            for (&[d, e], &v) in y {
                put(&mut z, [a, b, d, e], c * v);
            }
        }
        z
    }
    fn kul(g: &B, x: &L) -> T {
        let mut o = T::new();
        for (&[a, c], &q) in g {
            let l = L::from([(a, I)]);
            let r = L::from([(c, I)]);
            add(&mut o, &bs(&bivec(&l, x), &bivec(&r, x)), q);
        }
        o
    }
    fn weight(a: [usize; 4]) -> W {
        std::array::from_fn(|i| a.into_iter().map(|j| vw(j)[i]).sum())
    }
    fn act(t: &T, i: usize, up: bool) -> T {
        let (e, f) = root(i, up);
        let mut z = T::new();
        for (&k, &v) in t {
            for m in 0..4 {
                if let Some((x, c)) = rs(k[m], e, f) {
                    let mut a = k;
                    a[m] = x;
                    let (Some((a0, a1, s)), Some((a2, a3, u))) =
                        (wedge(a[0], a[1]), wedge(a[2], a[3]))
                    else {
                        continue;
                    };
                    put(&mut z, [a0, a1, a2, a3], v * c * s * u);
                }
            }
        }
        z
    }
    #[derive(Default)]
    struct PB(Map<[usize; 4], (T, Words)>);
    impl PB {
        fn enter(&mut self, mut t: T, mut w: Words) -> bool {
            while let Some((&a, &v)) = t.first_key_value() {
                if let Some((k, b)) = self.0.get(&a) {
                    add(&mut t, k, -v);
                    addw(&mut w, b, -v);
                } else {
                    assert!(v.unit());
                    let iv = I / v;
                    t.values_mut().for_each(|x| *x = *x * iv);
                    w.values_mut().for_each(|x| *x = *x * iv);
                    self.0.insert(a, (t, w));
                    return true;
                }
            }
            false
        }
        fn read(&self, mut t: T) -> Words {
            let mut m = Words::new();
            while let Some((&a, &v)) = t.first_key_value() {
                let (x, w) = self.0.get(&a).expect("target outside weight space");
                add(&mut t, x, -v);
                addw(&mut m, w, v);
            }
            m
        }
    }
    fn solve(t: &T, h: &T) -> (Words, usize, usize) {
        let demand: Set<_> = t.keys().copied().map(weight).collect();
        let wh = weight(*h.first_key_value().unwrap().0);
        assert!(demand.iter().all(|&x| below(wh, x)));
        let mut bags = Map::<W, PB>::new();
        let mut q = std::collections::VecDeque::from([(wh, h.clone(), vec![])]);
        let mut trials = 0;
        while let Some((w, v, wd)) = q.pop_front() {
            trials += 1;
            assert!(trials < 100_000);
            if !bags
                .entry(w)
                .or_default()
                .enter(v.clone(), Words::from([(wd.clone(), I)]))
            {
                continue;
            }
            for j in 0..5 {
                let x = act(&v, j, false);
                if let Some((&a, _)) = x.first_key_value() {
                    let u = weight(a);
                    assert!(x.keys().all(|&a| weight(a) == u));
                    if demand.iter().any(|&d| below(u, d)) {
                        let mut w = wd.clone();
                        w.push(j);
                        q.push_back((u, x, w));
                    }
                }
            }
        }
        let mut by = Map::<W, T>::new();
        for (&a, &v) in t {
            put(by.entry(weight(a)).or_default(), a, v);
        }
        let mut out = Words::new();
        for (w, t) in by {
            addw(&mut out, &bags[&w].read(t), I);
        }
        assert!(out.values().all(|v| v.1 % P != 0));
        let mut chk = T::new();
        for (w, &v) in &out {
            let mut at = h.clone();
            for &r in w {
                at = act(&at, r, false);
            }
            add(&mut chk, &at, v);
        }
        assert_eq!(&chk, t);
        (out, bags.values().map(|x| x.0.len()).sum(), trials)
    }
    fn round(n: i128, d: i128) -> Q {
        Q::n(n, d)
    }
    fn asm(y: &T, f: &[Map<usize, QC>]) -> Map<[usize; 4], QC> {
        let mut z = Map::new();
        for (&[a, b, c, d], &u) in y {
            for (&i, &p) in &f[a] {
                for (&j, &q) in &f[b] {
                    let Some((i, j, s)) = wedge(i, j) else {
                        continue;
                    };
                    for (&k, &r) in &f[c] {
                        for (&l, &v) in &f[d] {
                            let Some((k, l, e)) = wedge(k, l) else {
                                continue;
                            };
                            pc(&mut z, [i, j, k, l], p * q * r * v * QC(u * s * e, O));
                        }
                    }
                }
            }
        }
        z
    }
    fn vector_bridge() -> Vec<Map<usize, QC>> {
        let mut f = vec![];
        for i in 2..=5 {
            f.push(Map::from([(i, QC(I, O))]));
        }
        f.push(Map::from([
            (0, QC(I, O)),
            (1, QC(O, round(-1, 2))),
            (6, QC(O, -I)),
        ]));
        for i in 7..=10 {
            f.push(Map::from([(i, QC(I, O))]));
        }
        f.push(Map::from([
            (0, QC(round(1, 2), O)),
            (1, QC(O, round(1, 4))),
            (6, QC(O, round(1, 2))),
        ]));
        f.push(Map::from([(1, QC(I, O)), (6, QC(Q::a(-2), O))]));
        f
    }
    fn inner(a: &Map<usize, QC>, b: &Map<usize, QC>) -> QC {
        let d = [0, 6, 7, 8, 9, 10, 1, 2, 3, 4, 5];
        a.iter().fold(QC(O, O), |z, (&i, &x)| {
            z + x * b.get(&d[i]).copied().unwrap_or(QC(O, O))
        })
    }
    fn tojson(a: &T, s: QC) -> Value {
        json!(
            a.iter()
                .map(|(k, &x)| json!([k, (s * QC(x, O)).ser()]))
                .collect::<Vec<_>>()
        )
    }
    fn natural() -> Vec<T> {
        let x = L::from([(2, I)]);
        let p = L::from([(1, I), (6, Q::a(-2))]);
        let n = L::from([(1, I), (6, Q::a(2))]);
        let pp = bivec(&p, &x);
        let nn = bivec(&n, &x);
        let mut wg = B::from([([0, 0], I)]);
        for j in 2..=5 {
            wg.insert([j, j + 5], I);
            wg.insert([j + 5, j], I);
        }
        for (&a, &c) in &n {
            for (&b, &v) in &n {
                put(&mut wg, [a, b], c * v * round(1, 4));
            }
        }
        let k = kul(&wg, &x);
        let mut r = T::new();
        add(&mut r, &bs(&nn, &nn), round(1, 16));
        add(&mut r, &k, round(-1, 32));
        let mut h = T::new();
        add(&mut h, &bs(&nn, &pp), round(-1, 16));
        add(&mut h, &bs(&pp, &nn), round(-1, 16));
        let mut s = T::new();
        add(&mut s, &bs(&pp, &pp), round(1, 16));
        add(&mut s, &k, round(1, 32));
        vec![r, h, s]
    }
    pub fn go() {
        let f = vector_bridge();
        for a in 0..11 {
            for b in 0..11 {
                assert_eq!(
                    inner(&f[a], &f[b]),
                    QC(
                        if a == 10 && b == 10 {
                            Q::a(-4)
                        } else if a < 10 && b == dual(a) {
                            I
                        } else {
                            O
                        },
                        O
                    )
                );
            }
        }
        let x = L::from([(0, I)]);
        let p = L::from([(10, I)]);
        let n0 = L::from([(4, I), (9, Q::a(-2))]);
        let x2 = L::from([(1, I)]);
        let pp = bivec(&p, &x);
        let nn = bivec(&n0, &x);
        let xx = bivec(&x, &x2);
        let g: B = (0..10).map(|a| ([a, dual(a)], I)).collect();
        let k = kul(&g, &x);
        let mut v770 = T::new();
        add(&mut v770, &bs(&nn, &nn), round(-1, 16));
        add(&mut v770, &k, round(-1, 32));
        let mut v320 = T::new();
        add(&mut v320, &bs(&nn, &pp), round(-1, 16));
        add(&mut v320, &bs(&pp, &nn), round(-1, 16));
        let mut v54 = T::new();
        add(&mut v54, &bs(&pp, &pp), round(1, 16));
        add(&mut v54, &k, round(1, 32));
        let mut h320 = bs(&pp, &xx);
        add(&mut h320, &bs(&xx, &pp), I);
        let natural = natural();
        let mut out = vec![];
        let mut sum = Map::new();
        for (i, (kind, t, top, fac, want)) in [
            (770, v770, bs(&xx, &xx), QC(I, O), [4, 4, 0, 0, 0]),
            (320, v320, h320, QC(O, I), [4, 2, 0, 0, 0]),
            (54, v54.clone(), v54, QC(I, O), [4, 0, 0, 0, 0]),
        ]
        .into_iter()
        .enumerate()
        {
            assert!(top.keys().all(|&k| weight(k) == want));
            for r in 0..5 {
                assert!(act(&top, r, true).is_empty());
            }
            let got = asm(&t, &f)
                .into_iter()
                .map(|(k, x)| (k, x * fac))
                .collect::<Map<_, _>>();
            assert_eq!(
                got,
                natural[i].iter().map(|(&k, &x)| (k, QC(x, O))).collect()
            );
            for (&k, &x) in &got {
                pc(&mut sum, k, x);
            }
            let (w, piv, tries) = solve(&t, &top);
            let words: Vec<_> = w
                .iter()
                .map(|(word, &v)| {
                    let x = fac * QC(v, O);
                    let den = x.0.1 * x.1.1;
                    assert_ne!(den % P, 0);
                    json!([
                        word,
                        [
                            (x.0.0 * (den / x.0.1)).to_string(),
                            (x.1.0 * (den / x.1.1)).to_string(),
                            den.to_string()
                        ]
                    ])
                })
                .collect();
            out.push(json!({"kind":kind,"doubled_highest_weight":want,"highest":tojson(&top,QC(I,O)),"split_projection":tojson(&t,fac),"lowering_words":words,"pbw_pivots":piv,"pbw_visited":tries}));
        }
        assert_eq!(sum, Map::from([([2, 6, 2, 6], QC(I, O))]));
        println!(
            "{}",
            json!({"schema":"p05-1144-marked-d5-pbw-v1","c_squared":-1,"c_mod_65521":41224,"coordinate_order":["X1","X2","X3","X4","X5","Y1","Y2","Y3","Y4","Y5","p"],"word_convention":"zero-based simple-root index; apply left to right listed; rs(v,e,f)=<f,v>e-<e,v>f","positive_root_pairs":(0..5).map(|r|root(r,true)).collect::<Vec<_>>(),"negative_root_pairs":(0..5).map(|r|root(r,false)).collect::<Vec<_>>(),"bridge":f.iter().map(|z|z.iter().map(|(&i,v)|json!([i,v.ser()])).collect::<Vec<_>>()).collect::<Vec<_>>(),"checks":"signed bridge metric, highest roots and weights, unit exact PBW basis, normalized ambient projection identity","branches":out})
        );
    }
}
fn main() {
    marked::go();
}
