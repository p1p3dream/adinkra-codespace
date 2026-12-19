mod model {
    #![allow(dead_code)]
    include!("../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    type K = [usize; 4];
    type T = Map<K, QC>;
    type Words = Map<Vec<usize>, QC>;
    const U: QC = QC(I, O);
    const Z: QC = QC(O, O);
    fn r(a: i128, b: i128) -> QC {
        QC(Q::n(a, b), O)
    }
    fn cv(a: i128, b: i128) -> QC {
        QC(O, Q::n(a, b))
    }
    fn neg(x: QC) -> QC {
        QC(-x.0, -x.1)
    }
    fn qi(x: QC) -> QC {
        let d = x.0 * x.0 + x.1 * x.1;
        QC(x.0 / d, -x.1 / d)
    }
    fn unit(x: QC) -> bool {
        x.0.1 % P != 0 && x.1.1 % P != 0 && x.m() != 0
    }
    fn addc<A: Ord + Clone>(z: &mut Map<A, QC>, a: &Map<A, QC>, c: QC) {
        for (k, &v) in a {
            pc(z, k.clone(), v * c);
        }
    }
    fn sc<A: Ord + Clone>(a: &Map<A, QC>, c: QC) -> Map<A, QC> {
        let mut z = Map::new();
        addc(&mut z, a, c);
        z
    }
    fn wt([a, b, d, s]: K) -> W {
        std::array::from_fn(|i| vw(a)[i] + vw(b)[i] + vw(d)[i] + sw(s)[i])
    }
    fn act(t: &T, e: usize, f: usize) -> T {
        let mut z = T::new();
        for (&k, &x) in t {
            for j in 0..3 {
                if let Some((i, q)) = rs(k[j], e, f) {
                    let mut u = k;
                    u[j] = i;
                    if let Some((a, b, c)) = wedge(u[1], u[2]) {
                        u[1] = a;
                        u[2] = b;
                        pc(&mut z, u, x * QC(q * c, O));
                    }
                }
            }
            for (a, b, d) in [(e, f, Q::n(1, 4)), (f, e, Q::n(-1, 4))] {
                if let Some((s, q)) = gamma(b, k[3]) {
                    if let Some((t, u)) = gamma(a, s) {
                        pc(&mut z, [k[0], k[1], k[2], t], x * QC(q * u * d, O));
                    }
                }
            }
        }
        z
    }
    fn cas(t: &T) -> T {
        let mut z = T::new();
        for a in 0..10 {
            for b in a + 1..10 {
                addc(&mut z, &act(&act(t, dual(a), dual(b)), a, b), neg(U));
            }
        }
        z
    }
    fn eig(x: W) -> i128 {
        (0..5)
            .map(|i| i128::from(x[i]) * i128::from(x[i] + 4 * (4 - i) as i32))
            .sum()
    }
    fn eps(k: K) -> i32 {
        let e = k[..3].iter().filter(|&&v| v < 10).count() + k[3].count_ones() as usize;
        if e % 2 == 0 { 1 } else { -1 }
    }
    #[derive(Default)]
    struct PB(Map<K, (T, Words)>);
    impl PB {
        fn put(&mut self, mut z: T, mut w: Words) -> bool {
            while let Some((&k, &x)) = z.first_key_value() {
                if let Some((p, q)) = self.0.get(&k) {
                    addc(&mut z, p, neg(x));
                    addc(&mut w, q, neg(x));
                } else {
                    assert!(unit(x));
                    let t = qi(x);
                    self.0.insert(k, (sc(&z, t), sc(&w, t)));
                    return true;
                }
            }
            false
        }
        fn read(&self, mut z: T) -> Words {
            let mut out = Words::new();
            while let Some((&k, &x)) = z.first_key_value() {
                let (a, b) = self.0.get(&k).expect("PBW span");
                addc(&mut z, a, neg(x));
                addc(&mut out, b, x);
            }
            out
        }
    }
    fn top(v: &T, target: W) -> (T, Vec<usize>) {
        let w = wt(*v.first_key_value().unwrap().0);
        let mut z: T = v
            .iter()
            .filter(|&(&k, _)| wt(k) == w)
            .map(|(&k, &x)| (k, x))
            .collect();
        let mut word = vec![];
        loop {
            let mut next = None;
            for j in 0..5 {
                let (a, b) = root(j, true);
                let y = act(&z, a, b);
                if !y.is_empty() {
                    next = Some((j, y));
                    break;
                }
            }
            match next {
                Some((i, x)) => {
                    word.push(i);
                    z = x;
                    assert!(word.len() <= 40);
                }
                None => break,
            }
        }
        assert!(z.keys().all(|&k| wt(k) == target));
        let c = *z.first_key_value().unwrap().1;
        assert!(unit(c));
        (sc(&z, qi(c)), word)
    }
    fn solve(t: &T, h: &T) -> (Words, usize, usize) {
        let d: Set<_> = t.keys().copied().map(wt).collect();
        let w = wt(*h.first_key_value().unwrap().0);
        assert!(d.iter().all(|&x| below(w, x)));
        let mut todo = std::collections::VecDeque::from([(w, h.clone(), vec![])]);
        let mut spaces = Map::<W, PB>::new();
        let mut seen = 0;
        while let Some((w, v, word)) = todo.pop_front() {
            seen += 1;
            assert!(seen < 100_000);
            if !spaces
                .entry(w)
                .or_default()
                .put(v.clone(), Words::from([(word.clone(), U)]))
            {
                continue;
            }
            for j in 0..5 {
                let (a, b) = root(j, false);
                let y = act(&v, a, b);
                if let Some((&k, _)) = y.first_key_value() {
                    let u = wt(k);
                    assert!(y.keys().all(|&q| wt(q) == u));
                    if d.iter().any(|&q| below(u, q)) {
                        let mut s = word.clone();
                        s.push(j);
                        todo.push_back((u, y, s));
                    }
                }
            }
        }
        let mut by = Map::<W, T>::new();
        for (&k, &x) in t {
            pc(by.entry(wt(k)).or_default(), k, x);
        }
        let mut words = Words::new();
        for (k, z) in by {
            addc(&mut words, &spaces[&k].read(z), U);
        }
        let mut check = T::new();
        for (word, &x) in &words {
            let mut a = h.clone();
            for &j in word {
                let (e, f) = root(j, false);
                a = act(&a, e, f);
            }
            addc(&mut check, &a, x);
        }
        assert_eq!(&check, t);
        (words, spaces.values().map(|x| x.0.len()).sum(), seen)
    }
    fn lis(x: QC) -> [String; 3] {
        let d = x.0.1 * x.1.1;
        assert_ne!(d % P, 0);
        [
            (x.0.0 * (d / x.0.1)).to_string(),
            (x.1.0 * (d / x.1.1)).to_string(),
            d.to_string(),
        ]
    }
    fn frac(v: &Value) -> QC {
        let z: Vec<i128> = v
            .as_array()
            .unwrap()
            .iter()
            .map(|s| s.as_str().unwrap().parse().unwrap())
            .collect();
        assert_eq!(z.len(), 3);
        QC(Q::n(z[0], z[2]), Q::n(z[1], z[2]))
    }
    fn bridge_doc(path: &str) -> (Vec<Map<usize, QC>>, Vec<Map<usize, QC>>) {
        let b = fs::read(path).unwrap();
        assert_eq!(
            h(&b),
            "6f96e2a158e7cdfefe27b87eaf4e34053cc92809befadadab2cc938558bb8b78"
        );
        let j: Value = serde_json::from_slice(&b).unwrap();
        assert_eq!(j["native_spin_vacuum_p_sign"], 1);
        let rd = |key: &str| {
            j[key]
                .as_array()
                .unwrap()
                .iter()
                .map(|r| {
                    r.as_array()
                        .unwrap()
                        .iter()
                        .map(|p| (p[0].as_u64().unwrap() as usize, frac(&p[1])))
                        .collect::<Map<_, _>>()
                })
                .collect::<Vec<_>>()
        };
        let mut v = rd("vector_bridge");
        assert_eq!(v.len(), 10);
        v.push(Map::from([(1, U), (6, r(-2, 1))]));
        (v, rd("spin_bridge"))
    }
    fn ambient(t: &T, vec: &[Map<usize, QC>], spin: &[Map<usize, QC>]) -> T {
        let mut z = T::new();
        for (&[a, b, c, d], &x) in t {
            for (&i, &p) in &vec[a] {
                for (&j, &q) in &vec[b] {
                    for (&k, &v) in &vec[c] {
                        if let Some((l, m, s)) = wedge(j, k) {
                            for (&n, &w) in &spin[d] {
                                pc(&mut z, [i, l, m, n], x * p * q * v * w * QC(s, O));
                            }
                        }
                    }
                }
            }
        }
        z
    }
    fn ser_t(t: &T) -> Value {
        json!(
            t.iter()
                .map(|(k, &v)| json!([k, lis(v)]))
                .collect::<Vec<_>>()
        )
    }
    type Gam = Vec<Vec<Vec<(usize, i32)>>>;
    fn load_raw(path: &str) -> Gam {
        let b = fs::read(path).unwrap();
        assert_eq!(
            h(&b),
            "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
        );
        (0..11)
            .map(|v| {
                (0..32)
                    .map(|s| {
                        (0..32)
                            .filter_map(|i| {
                                let p = 72 + 2 * (1024 * v + 32 * s + i);
                                let x = i32::from(i16::from_le_bytes([b[p], b[p + 1]]))
                                    * if (1..=5).contains(&v) { 2 } else { 1 };
                                (x != 0).then_some((i, x))
                            })
                            .collect()
                    })
                    .collect()
            })
            .collect()
    }
    fn rawcheck(t: &T, e: i32, g: &Gam) {
        let mut tau = Map::new();
        let mut z = T::new();
        let vmark = |v: usize| match v {
            1 => (6, r(-2, 1)),
            6 => (1, r(-1, 2)),
            _ => (v, r(-1, 1)),
        };
        for (&[a, b, c, s], &q) in t {
            for &(j, x) in &g[b][s] {
                pc(&mut tau, [a, c, j], q * r(x as i128, 1));
            }
            for &(j, x) in &g[c][s] {
                pc(&mut tau, [a, b, j], q * r(-i128::from(x), 1));
            }
            let (a, x) = vmark(a);
            let (b, y) = vmark(b);
            let (c, w) = vmark(c);
            let (b, c, sign) = wedge(b, c).unwrap();
            for (k, f) in [(1, 1), (6, -2)] {
                for &(j, d) in &g[k][s] {
                    pc(
                        &mut z,
                        [a, b, c, j],
                        q * x * y * w * QC(sign, O) * cv(-i128::from(d * f), 2),
                    );
                }
            }
        }
        assert!(tau.is_empty());
        assert_eq!(z, sc(t, r(e as i128, 1)));
    }
    pub fn go() {
        let args: Vec<_> = std::env::args().collect();
        let (vec, spin) = bridge_doc(&args[1]);
        let raw = args.get(2).map(|p| load_raw(p));
        let ell = Map::from([(4, cv(1, 4)), (9, cv(-1, 2)), (10, r(-1, 4))]);
        let mut v = T::new();
        for (&i, &a) in &ell {
            for (&j, &b) in &ell {
                let (k, l, s) = wedge(j, 0).unwrap();
                for (mu, x) in [(0, 1), (16, 2)] {
                    pc(&mut v, [i, k, l, mu], a * b * r(x, 1) * QC(s, O));
                }
            }
        }
        assert_eq!(
            ambient(&v, &vec, &spin),
            T::from([([6, 2, 6, 15], r(-1, 2))])
        );
        let families: [[i32; 5]; 4] = [
            [3, 1, 1, 1, 1],
            [3, 3, 1, 1, 1],
            [5, 1, 1, 1, 1],
            [5, 3, 1, 1, 1],
        ];
        let eigen = families.map(eig);
        let mut powers = vec![v.clone()];
        for i in 0..3 {
            powers.push(cas(&powers[i]));
        }
        let mut out = vec![];
        let mut recon = T::new();
        for (i, kind) in [144, 560, 720, 3696].into_iter().enumerate() {
            let mut scalar = vec![I];
            for j in 0..4 {
                if i == j {
                    continue;
                }
                let mut q = vec![O; scalar.len() + 1];
                for (k, &c) in scalar.iter().enumerate() {
                    q[k] = q[k] - c * Q::n(eigen[j], eigen[i] - eigen[j]);
                    q[k + 1] = q[k + 1] + c * Q::n(4, eigen[i] - eigen[j]);
                }
                scalar = q;
            }
            let mut piece = T::new();
            for (k, &x) in scalar.iter().enumerate() {
                addc(&mut piece, &powers[k], QC(x, O));
            }
            assert!(!piece.is_empty());
            assert_eq!(cas(&piece), sc(&piece, r(eigen[i], 4)));
            for e in [-1, 1] {
                let gev: T = piece
                    .iter()
                    .filter(|&(&k, _)| eps(k) == e)
                    .map(|(&k, &v)| (k, v))
                    .collect();
                assert!(!gev.is_empty(), "zero pinned branch {kind} {e}");
                if let Some(ref g) = raw {
                    rawcheck(&ambient(&gev, &vec, &spin), e, g);
                }
                let mut found = None;
                for s in [-1, 1] {
                    let mut tw = families[i];
                    tw[4] = s;
                    // Geometry-center chirality and highest D5 last sign are not
                    // identified by name. Extract actual maximal weight via roots.
                    let hp = raise(&gev);
                    if hp.0.keys().all(|&k| wt(k) == tw) {
                        found = Some((tw, hp));
                        break;
                    }
                }
                let (w, (h, rw)) = found.expect("branch chirality not marked");
                let (words, piv, seen) = solve(&gev, &h);
                addc(&mut recon, &gev, U);
                out.push(json!({"kind":kind,"center_epsilon":e,"source_last_weight":w[4],"doubled_highest_weight":w,"casimir4":eigen[i],"highest":ser_t(&h),"split_projection":ser_t(&gev),"lowering_words":words.iter().map(|(w,&x)|json!([w,lis(x)])).collect::<Vec<_>>(),"extraction_raising_words":rw,"pbw_pivots":piv,"pbw_visited":seen}));
            }
        }
        assert_eq!(recon, v);
        println!(
            "{}",
            json!({"schema":"p05-10240-marked-d5-tensor-spinor-atlas-v1","c_mod_65521":41224,"coordinate_order":["X1","X2","X3","X4","X5","Y1","Y2","Y3","Y4","Y5","p"],"tensor_order":["vector","bivector_a","bivector_b","fock_spinor_mask"],"word_convention":"zero-based simple roots applied chronologically left to right; R(e,f) matches prior marked solver","positive_root_pairs":(0..5).map(|i|root(i,true)).collect::<Vec<_>>(),"negative_root_pairs":(0..5).map(|i|root(i,false)).collect::<Vec<_>>(),"signed_ambient_probe":ser_t(&ambient(&v,&vec,&spin)),"split_probe":ser_t(&v),"branches":out})
        );
    }
    fn raise(v: &T) -> (T, Vec<usize>) {
        let w = wt(*v.first_key_value().unwrap().0);
        let mut z: T = v
            .iter()
            .filter(|&(&k, _)| wt(k) == w)
            .map(|(&k, &x)| (k, x))
            .collect();
        let mut word = vec![];
        loop {
            let mut next = None;
            for j in 0..5 {
                let (a, b) = root(j, true);
                let y = act(&z, a, b);
                if !y.is_empty() {
                    next = Some((j, y));
                    break;
                }
            }
            match next {
                Some((j, y)) => {
                    z = y;
                    word.push(j);
                    assert!(word.len() < 40);
                }
                None => break,
            }
        }
        let c = *z.first_key_value().unwrap().1;
        assert!(unit(c));
        (sc(&z, qi(c)), word)
    }
}
fn main() {
    model::go();
}
