mod model {
    #![allow(dead_code)]
    include!("model.inc.rs");
    type K = [usize; 7];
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
        if x.1 == O {
            return QC(I / x.0, O);
        }
        if x.0 == O {
            return QC(O, -I / x.1);
        }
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
    fn wt(a: K) -> W {
        std::array::from_fn(|i| a.iter().map(|&j| vw(j)[i]).sum())
    }
    fn canon(mut a: K) -> Option<(K, Q)> {
        let (r, s, p) = wedge(a[3], a[4])?;
        let (u, v, q) = wedge(a[5], a[6])?;
        a[3] = r;
        a[4] = s;
        a[5] = u;
        a[6] = v;
        Some((a, p * q))
    }
    fn act(t: &T, e: usize, f: usize) -> T {
        let mut z = T::new();
        for (&k, &x) in t {
            for j in 0..7 {
                if let Some((i, q)) = rs(k[j], e, f) {
                    let mut u = k;
                    u[j] = i;
                    if let Some((v, s)) = canon(u) {
                        pc(&mut z, v, x * QC(q * s, O));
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
        let d = (x.0.1 / gcd(x.0.1, x.1.1)) * x.1.1;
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
    fn ambient(t: &T, v: &[Map<usize, QC>]) -> T {
        let mut z = T::new();
        for (&[a, b, c, d, e, f, g], &o) in t {
            for (&aa, &p) in &v[a] {
                for (&bb, &q) in &v[b] {
                    for (&cc, &r) in &v[c] {
                        for (&dd, &s) in &v[d] {
                            for (&ee, &u) in &v[e] {
                                for (&ff, &w) in &v[f] {
                                    for (&gg, &h) in &v[g] {
                                        if let Some((k, sg)) = canon([aa, bb, cc, dd, ee, ff, gg]) {
                                            pc(
                                                &mut z,
                                                k,
                                                o * p * q * r * s * u * w * h * QC(sg, O),
                                            );
                                        }
                                    }
                                }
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
    pub fn go() {
        let args: Vec<_> = std::env::args().collect();
        let (vec, _) = bridge_doc(&args[1]);
        let ell = Map::from([(4, cv(1, 4)), (9, cv(-1, 2)), (10, r(-1, 4))]);
        let mut v = T::new();
        for (&a, &x) in &ell {
            for (&b, &y) in &ell {
                for (&d, &q) in &ell {
                    for (&e, &t) in &ell {
                        for (&f, &u) in &ell {
                            let (k, s) = canon([a, b, f, e, 0, d, 0]).unwrap();
                            pc(&mut v, k, x * y * q * t * u * QC(s, O));
                        }
                    }
                }
            }
        }
        assert_eq!(ambient(&v, &vec), T::from([([6, 6, 6, 2, 6, 2, 6], U)]));
        // J=L(y,k): y=Y1=a7, y·x=1, k=(p+n)/2.
        // Act on all seven slots: ell -> -y, x -> k.
        let kr = Map::from([(4, cv(1, 2)), (9, cv(-1, 1)), (10, r(1, 2))]);

        let low = v;
        let mut v = T::new();
        for (&key, &coeff) in &low {
            for i in 0..7 {
                let action = match key[i] {
                    4 => Map::from([(5, cv(1, 1))]),
                    9 => Map::from([(5, cv(-1, 2))]),
                    10 => Map::from([(5, r(2, 1))]),
                    0 => kr.clone(),
                    _ => Map::new(),
                };
                for (d, c) in action {
                    let mut t = key;
                    t[i] = d;
                    if let Some((t, sg)) = canon(t) {
                        pc(&mut v, t, coeff * c * QC(sg, O));
                    }
                }
            }
        }
        let mut native = T::new();
        for i in 0..7 {
            let mut t = [6, 6, 6, 2, 6, 2, 6];
            let sg = if t[i] == 6 {
                t[i] = 7;
                r(-1, 1)
            } else {
                t[i] = 1;
                U
            };
            if let Some((t, q)) = canon(t) {
                pc(&mut native, t, sg * QC(q, O));
            }
        }
        assert_eq!(
            ambient(&v, &vec),
            native,
            "whole-seven-slot literal signed action"
        );
        assert!(!native.is_empty());
        let families = [
            (54, [4, 0, 0, 0, 0]),
            (320, [4, 2, 0, 0, 0]),
            (770, [4, 4, 0, 0, 0]),
            (210, [6, 0, 0, 0, 0]),
            (1386, [6, 2, 0, 0, 0]),
            (4410, [6, 4, 0, 0, 0]),
            (660, [8, 0, 0, 0, 0]),
            (4608, [8, 2, 0, 0, 0]),
            (16380, [8, 4, 0, 0, 0]),
            (1782, [10, 0, 0, 0, 0]),
            (12870, [10, 2, 0, 0, 0]),
            (48510, [10, 4, 0, 0, 0]),
        ];
        let eigen = families.map(|(_, w)| eig(w));
        let mut powers = vec![v.clone()];
        for i in 0..11 {
            powers.push(cas(&powers[i]));
        }
        let mut out = vec![];
        let mut recon = T::new();
        for (i, (kind, w)) in families.into_iter().enumerate() {
            let mut scalar = vec![I];
            for j in 0..12 {
                if j == i {
                    continue;
                }
                let mut q = vec![O; scalar.len() + 1];
                for (k, &x) in scalar.iter().enumerate() {
                    q[k] = q[k] - x * Q::n(eigen[j], eigen[i] - eigen[j]);
                    q[k + 1] = q[k + 1] + x * Q::n(4, eigen[i] - eigen[j]);
                }
                scalar = q;
            }
            let mut piece = T::new();
            for (k, &c) in scalar.iter().enumerate() {
                addc(&mut piece, &powers[k], QC(c, O));
            }
            if piece.is_empty() {
                out.push(json!({"kind":kind,"doubled_highest_weight":w,"casimir4":eigen[i],"highest":[],"split_projection":[],"lowering_words":[],"structural_mark_zero":true}));
                continue;
            }
            assert_eq!(cas(&piece), sc(&piece, r(eigen[i], 4)));
            let (h, rw) = top(&piece, w);
            let (words, piv, seen) = solve(&piece, &h);
            addc(&mut recon, &piece, U);
            out.push(json!({"kind":kind,"doubled_highest_weight":w,"casimir4":eigen[i],"highest":ser_t(&h),"split_projection":ser_t(&piece),"lowering_words":words.iter().map(|(w,&x)|json!([w,lis(x)])).collect::<Vec<_>>(),"extraction_raising_words":rw,"pbw_pivots":piv,"pbw_visited":seen}));
        }
        assert_eq!(recon, v);
        println!(
            "{}",
            json!({"schema":"p05-91960-boost-minus4-marked-d5-tensor-atlas-v1","c_mod_65521":41224,"coordinate_order":["X1","X2","X3","X4","X5","Y1","Y2","Y3","Y4","Y5","p"],"tensor_order":["vector1","vector2","vector3","pair1_a","pair1_b","pair2_a","pair2_b"],"word_convention":"zero-based simple roots, chronological left to right; prior marked R(e,f)","positive_root_pairs":(0..5).map(|i|root(i,true)).collect::<Vec<_>>(),"negative_root_pairs":(0..5).map(|i|root(i,false)).collect::<Vec<_>>(),"action":"L(Y1,k) on all seven slots, L(a,b)v=(a·v)b-(b·v)a","mu":-4,"compact_weight":[1,0,0,0],"deck_input_sign":1,"raw_poles":[[0,-4],[2,-2]],"signed_ambient_probe":ser_t(&ambient(&v,&vec)),"split_probe":ser_t(&v),"branches":out})
        );
    }
}
fn main() {
    model::go();
}
