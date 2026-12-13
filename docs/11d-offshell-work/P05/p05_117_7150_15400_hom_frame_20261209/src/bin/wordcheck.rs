mod review {
    #![allow(dead_code)]
    include!("../../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    type Key = (u16, Src);
    type Z = Map<usize, i64>;
    const P0: i64 = 65521;
    fn m0(q: i64) -> i64 {
        q.rem_euclid(P0)
    }
    fn inv(mut v: i64) -> i64 {
        assert_ne!(v, 0);
        let (mut x, mut n) = (1, P0 - 2);
        while n != 0 {
            if n & 1 != 0 {
                x = m0(x * v);
            }
            v = m0(v * v);
            n >>= 1;
        }
        x
    }
    fn mr(q: Q) -> i64 {
        assert_ne!(q.1 % P, 0, "nonintegral exact-lift matrix coefficient");
        m0((q.0 % P) as i64 * inv(q.1.rem_euclid(P) as i64))
    }
    fn ins<T: Ord + Copy>(a: &mut Map<T, i64>, k: T, v: i64) {
        let q = m0(v + a.get(&k).copied().unwrap_or(0));
        if q == 0 {
            a.remove(&k);
        } else {
            a.insert(k, q);
        }
    }
    fn n(v: &Value) -> usize {
        v.as_u64().unwrap() as usize
    }
    fn jf(x: &Value) -> i64 {
        if x[0].is_array() {
            let fr = |k: usize| {
                let v = &x[k];
                let i = |j: usize| {
                    v[j].as_str()
                        .unwrap()
                        .parse::<i128>()
                        .unwrap()
                        .rem_euclid(P0 as i128) as i64
                };
                m0(i(0) * inv(i(1)))
            };
            return m0(fr(0) + 41224 * fr(1));
        }
        let s: Vec<i64> = x
            .as_array()
            .unwrap()
            .iter()
            .map(|y| y.as_str().unwrap().parse().unwrap())
            .collect();
        assert_eq!(s.len(), 3);
        m0(m0(s[0] + 41224 * s[1]) * inv(m0(s[2])))
    }
    fn show(path: &str, want: &str) -> Value {
        let b = fs::read(path).unwrap();
        assert_eq!(h(&b), want);
        serde_json::from_slice(&b).unwrap()
    }
    fn lower(a: Map<Key, i64>, r: usize, ids: &[usize]) -> Map<Key, i64> {
        let mut out = Map::new();
        let (e, f) = root(r, false);
        for ((m, k), x) in a {
            for (z, q) in roots(k, r, false) {
                ins(&mut out, (m, z), x * mr(q));
            }
            for j in 0..16 {
                if m >> j & 1 == 0 {
                    continue;
                }
                if let Some((s, q)) = ss(ids[j], e, f) {
                    let t = ids.binary_search(&s).unwrap();
                    if m >> t & 1 != 0 {
                        continue;
                    }
                    let cross = ((j.min(t) + 1)..j.max(t))
                        .filter(|&i| m >> i & 1 == 1)
                        .count();
                    ins(
                        &mut out,
                        (m ^ (1 << j) ^ (1 << t), k),
                        x * mr(q * sign(cross as u32)),
                    );
                }
            }
        }
        out
    }
    pub fn words_run() {
        let a: Vec<_> = std::env::args().collect();
        let small = a[8] == "7150";
        assert!(small || a[8] == "15400");
        let exact = show(&a[2], &a[9]);
        assert_eq!(exact["branches"].as_array().unwrap().len(), 6);
        let sb = show(
            &a[3],
            "2a1929cb157ecc68f9ad600aa81d1c7efbb2a7b4de2a487a04187bcced20d49e",
        );
        let geom = show(
            &a[4],
            "6f96e2a158e7cdfefe27b87eaf4e34053cc92809befadadab2cc938558bb8b78",
        );
        let spl = |s: &str| {
            geom[s]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| {
                    x.as_array()
                        .unwrap()
                        .iter()
                        .map(|r| (n(&r[0]), jf(&r[1])))
                        .collect::<Map<_, _>>()
                })
                .collect::<Vec<_>>()
        };
        let (vb, gb) = (spl("vector_bridge"), spl("spin_bridge"));
        assert_eq!(geom["native_spin_vacuum_p_sign"], 1);
        assert_eq!((vb.len(), gb.len()), (10, 32));
        let ids: Vec<_> = (0usize..32).filter(|i| i.count_ones() % 2 == 1).collect();
        let mut one = Map::new();
        for r in sb["single_creator"]["one_creator_columns"]
            .as_array()
            .unwrap()
        {
            assert_eq!(r[1].as_array().unwrap().len(), 1);
            assert!(
                one.insert(n(&r[0]), (n(&r[1][0][0]), m0(41224 * jf(&r[1][0][1]))))
                    .is_none()
            );
        }
        assert_eq!(one.keys().copied().collect::<Vec<_>>(), ids);
        assert_eq!(one.values().map(|x| x.0).collect::<Set<_>>().len(), 16);
        assert!(one.values().all(|x| x.1 != 0));
        let words: Map<_, _> = exact["branches"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| {
                let j = n(&p["kind"]);
                let w = p["lowering_words"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|x| {
                        (
                            serde_json::from_value::<Vec<usize>>(x[0].clone()).unwrap(),
                            jf(&x[1]),
                        )
                    })
                    .collect::<Vec<_>>();
                (j, w)
            })
            .collect();
        let grade: usize = a[7].parse().unwrap();
        let index = [grade]
            .into_iter()
            .map(|j| fs::read_to_string(format!("{}/j{j}-native.json", a[6])).unwrap())
            .collect::<Vec<_>>()
            .join("\n");
        let mut receipts = vec![];
        let mut seen = Set::new();
        let mut count = 0;
        for l in index.lines() {
            let panel: Value = serde_json::from_str(l).unwrap();
            let degree = n(&panel["degree"]);
            assert!(seen.insert(degree));
            let f = fs::read(format!("{}/j{degree}-native.tsv", a[6])).unwrap();
            let hash = h(&f);
            assert_eq!(panel["sha"], hash);
            let mut sealed = Map::<String, (i64, Map<[usize; 4], i64>)>::new();
            let mut lines = std::str::from_utf8(&f).unwrap().lines();
            assert_eq!(
                lines.next().unwrap(),
                "map_id\tepsilon\tpair_mask\ta\tb\tspin\tresidue"
            );
            for l in lines {
                let s: Vec<_> = l.split('\t').collect();
                assert_eq!(s.len(), 7);
                let chir = s[1].parse().unwrap();
                let mut k = [0; 4];
                for i in 0..4 {
                    k[i] = s[i + 2].parse().unwrap();
                }
                let x = s[6].parse().unwrap();
                assert!((1..P0).contains(&x));
                let old = sealed.entry(s[0].to_owned()).or_insert((chir, Map::new()));
                assert_eq!(old.0, chir);
                assert!(old.1.insert(k, x).is_none());
            }
            let mut cm = vec![];
            let mut meta = Map::new();
            for q in panel["maps"].as_array().unwrap() {
                assert!(meta.insert(q["map_id"].as_str().unwrap(), q).is_none());
            }
            for g in 0..2 {
                {
                    for kind in if small {
                        [54, 320, 770, 210, 1386, 4410]
                    } else {
                        [120, 210, 945, 1728, 4312, 8085]
                    } {
                        let bytes =
                            fs::read(format!("{}/j{degree}-g{g}-s{kind}.json", a[5])).unwrap();
                        let digest = h(&bytes);
                        let v: Value = serde_json::from_slice(&bytes).unwrap();
                        for k in v["maps"].as_array().unwrap() {
                            let id = k["map_id"].as_str().unwrap();
                            let s = meta.remove(id).unwrap();
                            assert_eq!(s["highest_sha"], digest);
                            let mut start = Map::new();
                            for r in k["entries"].as_array().unwrap() {
                                let [m, a, b, c]: [usize; 4] =
                                    serde_json::from_value(r[0].clone()).unwrap();
                                assert!(
                                    start
                                        .insert((m as u16, [a, b, c]), r[1].as_i64().unwrap())
                                        .is_none()
                                );
                            }
                            let mut split = Map::new();
                            for (w, q) in &words[&kind] {
                                let mut z = start.clone();
                                for &j in w {
                                    z = lower(z, j, &ids);
                                }
                                for (k, v) in z {
                                    ins(&mut split, k, v * q);
                                }
                            }
                            let mut native = Map::new();
                            for ((m, [i, j, c]), x) in split {
                                let ss: Vec<_> = ids
                                    .iter()
                                    .enumerate()
                                    .filter(|(i, _)| m >> i & 1 == 1)
                                    .map(|(_, v)| one[v])
                                    .collect();
                                let n = ss.iter().map(|t| 1usize << t.0).sum::<usize>();
                                assert_eq!(n.count_ones() as usize, degree);
                                let parity = (0..ss.len())
                                    .flat_map(|a| (a + 1..ss.len()).map(move |b| (a, b)))
                                    .filter(|&(a, b)| ss[a].0 > ss[b].0)
                                    .count();
                                let x = ss.iter().fold(
                                    x * if parity % 2 == 0 { 1 } else { -1 },
                                    |v, &(_, q)| m0(v * q),
                                );
                                for (&a, &u) in &vb[i] {
                                    for (&b, &v) in &vb[j] {
                                        if a == b {
                                            continue;
                                        }
                                        let (i, j, sg) = if a < b { (a, b, 1) } else { (b, a, -1) };
                                        for (&s, &q) in &gb[c] {
                                            ins(
                                                &mut native,
                                                [n, i, j, s],
                                                m0(m0(m0(x * u) * v) * q) * sg,
                                            );
                                        }
                                    }
                                }
                            }
                            let (chir, expected) = sealed.remove(id).unwrap();
                            assert_eq!(chir, if g == 0 { 1 } else { -1 });
                            assert_eq!(native, expected, "signed lowering or bridge {id}");
                            assert_eq!(s["terms"], native.len());
                            count += native.len();
                            cm.push(id.to_owned());
                        }
                    }
                }
            }
            assert!(sealed.is_empty() && meta.is_empty());
            receipts.push(json!({"degree":degree,"sha":hash,"map_ids":cm}));
        }
        assert_eq!(seen, Set::from([grade]));
        assert_eq!(
            receipts
                .iter()
                .map(|r| r["map_ids"].as_array().unwrap().len())
                .sum::<usize>(),
            (if small {
                [2, 8, 13, 16]
            } else {
                [4, 16, 26, 29]
            })[grade / 2]
        );
        println!(
            "{}",
            json!({"schema":"p05-dual-tower-native-lowering-independent-termwise-v1","terms":count,"native":receipts,"compiler_output":false,"physical_reads":0})
        );
    }
}
fn main() {
    review::words_run();
}
