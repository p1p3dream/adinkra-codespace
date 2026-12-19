mod hook {
    #![allow(dead_code)]
    include!("../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    type A<const N: usize> = Map<[usize; N], Q>;
    type H<const N: usize> = Map<(usize, [usize; N]), Q>;
    type V = Map<usize, Q>;
    type T = H<4>;
    type Words = Map<Vec<usize>, Q>;
    type Key = (usize, [usize; 4]);
    fn f(a: i128, b: i128) -> Q {
        Q::n(a, b)
    }
    fn wt((a, k): Key) -> W {
        std::array::from_fn(|i| vw(a)[i] + k.iter().map(|&v| vw(v)[i]).sum::<i32>())
    }
    fn wedge_in<const N: usize, const M: usize>(v: &V, w: &A<N>) -> A<M> {
        assert_eq!(M, N + 1);
        let mut z = A::new();
        for (&a, &x) in v {
            for (&b, &y) in w {
                if b.contains(&a) {
                    continue;
                }
                let odd = b.iter().filter(|&&j| j < a).count() % 2;
                let mut key = [0; M];
                key[0] = a;
                key[1..].copy_from_slice(&b);
                key.sort_unstable();
                put(&mut z, key, x * y * if odd == 0 { I } else { -I });
            }
        }
        z
    }
    fn ctr<const N: usize, const M: usize>(
        v: &V,
        w: &A<N>,
        metric: &Map<(usize, usize), Q>,
    ) -> A<M> {
        assert_eq!(N, M + 1);
        let mut z = A::new();
        for (&a, &x) in v {
            for (&b, &y) in w {
                for i in 0..N {
                    if let Some(&t) = metric.get(&(a, b[i])) {
                        let mut k = [0; M];
                        k[..i].copy_from_slice(&b[..i]);
                        k[i..].copy_from_slice(&b[i + 1..]);
                        put(&mut z, k, x * y * t * sign(i as u32));
                    }
                }
            }
        }
        z
    }
    fn ten<const N: usize>(v: &V, w: &A<N>) -> H<N> {
        v.iter()
            .flat_map(|(&i, &c)| w.iter().map(move |(&k, &q)| ((i, k), c * q)))
            .collect()
    }
    fn ip(t: &H<3>, p: &V) -> T {
        let mut o = T::new();
        for (&(a, k), &c) in t {
            for (j, y) in wedge_in::<3, 4>(p, &A::from([(k, c)])) {
                put(&mut o, (a, j), y);
            }
        }
        o
    }
    fn totalw(t: &T) -> A<5> {
        let mut z = A::new();
        for (&(a, k), &c) in t {
            add(&mut z, &wedge_in(&V::from([(a, I)]), &A::from([(k, c)])), I);
        }
        z
    }
    fn totalc(t: &T, metric: &Map<(usize, usize), Q>) -> A<3> {
        let mut z = A::new();
        for (&(a, k), &c) in t {
            add(
                &mut z,
                &ctr(&V::from([(a, I)]), &A::from([(k, c)]), metric),
                I,
            );
        }
        z
    }
    fn split_metric() -> Map<(usize, usize), Q> {
        let mut z: Map<_, _> = (0..10).map(|i| ((i, dual(i)), I)).collect();
        z.insert((10, 10), Q::a(-4));
        z
    }
    fn g_from(u: &A<3>, coe: &[(V, V)]) -> T {
        let mut z = T::new();
        for (a, b) in coe {
            add(&mut z, &ten(a, &wedge_in(b, u)), I);
        }
        z
    }
    fn h_from(a: &A<4>, coe: &[(V, V)], m: &Map<(usize, usize), Q>) -> H<3> {
        let mut z = H::new();
        for (v, w) in coe {
            add(&mut z, &ten(v, &ctr(w, a, m)), I);
        }
        z
    }
    fn act(t: &T, r: usize, up: bool) -> T {
        let (e, f) = root(r, up);
        let mut z = T::new();
        for (&(a, k), &c) in t {
            if let Some((i, d)) = rs(a, e, f) {
                put(&mut z, (i, k), c * d);
            }
            for x in 0..4 {
                if let Some((j, u)) = rs(k[x], e, f) {
                    if k.contains(&j) {
                        continue;
                    }
                    let crossed = k
                        .iter()
                        .filter(|&&i| i > j.min(k[x]) && i < j.max(k[x]))
                        .count();
                    let mut g = k;
                    g[x] = j;
                    g.sort_unstable();
                    put(&mut z, (a, g), c * u * sign(crossed as u32));
                }
            }
        }
        z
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
    fn map_four(t: &T, b: &[Map<usize, QC>], factor: QC) -> Map<Key, QC> {
        let mut out = Map::new();
        for (&(a, [r, s, t, u]), &z) in t {
            for (&i, &x) in &b[a] {
                for (&j, &y) in &b[r] {
                    for (&k, &q) in &b[s] {
                        for (&l, &w) in &b[t] {
                            for (&m, &v) in &b[u] {
                                let mut d = [j, k, l, m];
                                if d.iter().collect::<Set<_>>().len() != 4 {
                                    continue;
                                }
                                let inv = (0..4)
                                    .flat_map(|i| (i + 1..4).map(move |j| (i, j)))
                                    .filter(|&(i, j)| d[i] > d[j])
                                    .count();
                                d.sort_unstable();
                                pc(
                                    &mut out,
                                    (i, d),
                                    x * y * q * w * v * factor * QC(z * sign(inv as u32), O),
                                );
                            }
                        }
                    }
                }
            }
        }
        out
    }
    fn get_targets(
        p: &V,
        n: &V,
        u: &A<3>,
        coe: &[(V, V)],
        m: &Map<(usize, usize), Q>,
        split: bool,
    ) -> [T; 4] {
        let nu = wedge_in::<3, 4>(n, u);
        let gu = g_from(u, coe);
        let hu = h_from(&nu, coe, m);
        let mut v1728 = T::new();
        add(&mut v1728, &ten(n, &nu), f(if split { -1 } else { 1 }, 16));
        add(&mut v1728, &gu, f(-1, 28));
        let mut b = ten(n, u);
        b.values_mut().for_each(|x| *x = *x * f(-1, 16));
        add(&mut b, &hu, f(1, 64));
        let v945 = ip(&b, p);
        let mut v210 = T::new();
        add(&mut v210, &ip(&hu, p), f(-1, 64));
        add(&mut v210, &ten(p, &nu), f(-1, 16));
        let mut v120 = T::new();
        add(&mut v120, &gu, f(1, 28));
        add(&mut v120, &ten(p, &wedge_in::<3, 4>(p, u)), f(1, 16));
        [v120, v210, v945, v1728]
    }
    fn serialize(t: &T, f: QC) -> Value {
        json!(
            t.iter()
                .map(|(k, &c)| json!([k, (QC(c, O) * f).ser()]))
                .collect::<Vec<_>>()
        )
    }
    pub fn go() {
        let m = split_metric();
        let coe: Vec<_> = (0..10)
            .map(|i| (V::from([(i, I)]), V::from([(dual(i), I)])))
            .collect();
        let p = V::from([(10, I)]);
        let nn = V::from([(4, I), (9, Q::a(-2))]);
        let u = A::from([([0, 1, 2], I)]);
        let up = A::from([([0, 1, 2, 3], I)]);
        let ts = get_targets(&p, &nn, &u, &coe, &m, true);
        let mut h120 = ten(&p, &wedge_in::<3, 4>(&p, &u));
        add(&mut h120, &g_from(&u, &coe), f(4, 7));
        let mut h210 = ten(&p, &up);
        add(&mut h210, &ip(&h_from(&up, &coe, &m), &p), f(1, 4));
        let h945 = ip(&ten(&V::from([(0, I)]), &u), &p);
        let h1728 = ten(&V::from([(0, I)]), &up);
        let bridge = bridge_hook();
        let md = [0, 6, 7, 8, 9, 10, 1, 2, 3, 4, 5];
        let n = V::from([(1, I), (6, Q::a(2))]);
        let p = V::from([(1, I), (6, Q::a(-2))]);
        let u = A::from([([2, 3, 4], I)]);
        let mut desired = vec![];
        for i in [0, 2, 3, 4, 5, 7, 8, 9, 10] {
            desired.push((V::from([(i, I)]), V::from([(md[i], I)])));
        }
        desired.push((
            n.clone(),
            n.iter().map(|(&i, &v)| (i, v * f(1, 4))).collect(),
        ));
        let natural = get_targets(
            &p,
            &n,
            &u,
            &desired,
            &(0..11).map(|i| ((i, md[i]), I)).collect(),
            false,
        );
        let mut result = vec![];
        let mut combined = Map::new();
        for (j, (kind, top, weight)) in [
            (120, h120, [2, 2, 2, 0, 0]),
            (210, h210, [2, 2, 2, 2, 0]),
            (945, h945, [4, 2, 2, 0, 0]),
            (1728, h1728, [4, 2, 2, 2, 0]),
        ]
        .into_iter()
        .enumerate()
        {
            let fac = if j == 1 || j == 2 { QC(O, I) } else { QC(I, O) };
            assert!(top.keys().all(|&k| wt(k) == weight));
            for r in 0..5 {
                assert!(act(&top, r, true).is_empty());
            }
            for a in [&ts[j], &top] {
                assert!(!a.is_empty());
                assert!(totalw(a).is_empty() && totalc(a, &m).is_empty());
            }
            let amb = map_four(&ts[j], &bridge, fac);
            assert_eq!(
                amb,
                natural[j].iter().map(|(&k, &x)| (k, QC(x, O))).collect()
            );
            for (&k, &v) in &amb {
                pc(&mut combined, k, v);
            }
            let (w, n, nt) = solve(&ts[j], &top);
            let words: Vec<_> = w
                .iter()
                .map(|(w, &q)| {
                    let x = QC(q, O) * fac;
                    let d = x.0.1 * x.1.1;
                    assert_ne!(d % P, 0);
                    json!([
                        w,
                        [
                            (x.0.0 * (d / x.0.1)).to_string(),
                            (x.1.0 * (d / x.1.1)).to_string(),
                            d.to_string()
                        ]
                    ])
                })
                .collect();
            result.push(json!({"kind":kind,"doubled_highest_weight":weight,"highest":serialize(&top,QC(I,O)),"split_projection":serialize(&ts[j],fac),"lowering_words":words,"pbw_pivots":n,"pbw_visited":nt}));
        }
        assert_eq!(combined, Map::from([((6, [2, 3, 4, 6]), QC(-I, O))]));
        println!(
            "{}",
            json!({"schema":"p05-3003-marked-d5-hook-atlas-v1","c_squared":-1,"c_mod_65521":41224,"coordinate_order":["X1","X2","X3","X4","X5","Y1","Y2","Y3","Y4","Y5","p"],"tensor_order":"[vector,ascending exterior four legs]","word_convention":"zero-based simple-root index; chronological left to right; rs(v,e,f)=<f,v>e-<e,v>f","positive_root_pairs":(0..5).map(|r|root(r,true)).collect::<Vec<_>>(),"negative_root_pairs":(0..5).map(|r|root(r,false)).collect::<Vec<_>>(),"bridge":bridge.iter().map(|v|v.iter().map(|(&i,x)|json!([i,x.ser()])).collect::<Vec<_>>()).collect::<Vec<_>>(),"checks":"exact highest roots, weights, wedge and trace, unit exact PBW pivots, each signed ambient branch and unit probe sum","branches":result})
        );
    }
}
fn main() {
    hook::go();
}
