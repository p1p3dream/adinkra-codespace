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
    fn eqs(degree: u32, gp: usize, w: W, ids: &[usize]) -> (Vec<Key>, Vec<Z>) {
        let mut cols = vec![];
        let mut rows = Map::<(usize, Key), Z>::new();
        for mask in 0..=65535u16 {
            if mask.count_ones() != degree {
                continue;
            }
            let occupied: Vec<_> = (0..16).filter(|&j| mask >> j & 1 != 0).collect();
            let cw: W = std::array::from_fn(|j| occupied.iter().map(|&i| sw(ids[i])[j]).sum());
            for a in 0..10 {
                for b in a + 1..10 {
                    for s in 0usize..32 {
                        if s.count_ones() as usize % 2 != gp {
                            continue;
                        }
                        let k = [a, b, s];
                        let gw = suw(k);
                        if (0..5).any(|i| cw[i] + gw[i] != w[i]) {
                            continue;
                        }
                        let col = cols.len();
                        cols.push((mask, k));
                        for ((i, j), c) in tr(k) {
                            ins(rows.entry((0, (mask, [i, 0, j]))).or_default(), col, mr(c));
                        }
                        for r in 0..5 {
                            for (t, c) in roots(k, r, true) {
                                ins(rows.entry((r + 1, (mask, t))).or_default(), col, mr(c));
                            }
                            let (e, f) = root(r, true);
                            for &j in &occupied {
                                if let Some((t, c)) = ss(ids[j], e, f) {
                                    let i = ids.binary_search(&t).unwrap();
                                    if occupied.contains(&i) {
                                        continue;
                                    }
                                    let ex = occupied
                                        .iter()
                                        .filter(|&&v| v > j.min(i) && v < j.max(i))
                                        .count();
                                    let new = mask ^ (1 << i) ^ (1 << j);
                                    ins(
                                        rows.entry((r + 1, (new, k))).or_default(),
                                        col,
                                        mr(c * sign(ex as u32)),
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
        (cols, rows.into_values().collect())
    }
    // Only replay the published minor, in its prescribed order. Do not pick
    // another pivot or build a source frame.
    fn minor(rows: &[Z], p: &[[usize; 3]]) -> i64 {
        let ids: Map<_, _> = p.iter().enumerate().map(|(i, r)| (r[1], i)).collect();
        assert_eq!(ids.len(), p.len());
        assert_eq!(p.iter().map(|r| r[0]).collect::<Set<_>>().len(), p.len());
        let mut a: Vec<Z> = p
            .iter()
            .map(|r| {
                rows[r[0]]
                    .iter()
                    .filter_map(|(c, &v)| ids.get(c).map(|&j| (j, v)))
                    .collect()
            })
            .collect();
        let mut idx = vec![Set::new(); p.len()];
        for (i, r) in a.iter().enumerate() {
            for &j in r.keys() {
                idx[j].insert(i);
            }
        }
        let mut d = 1;
        for i in 0..p.len() {
            let here = std::mem::take(&mut a[i]);
            let q = here[&i];
            assert_eq!(q, p[i][2] as i64);
            d = m0(d * q);
            let iq = inv(q);
            for &j in here.keys() {
                assert!(idx[j].remove(&i));
            }
            let affected: Vec<_> = idx[i].iter().copied().collect();
            for j in affected {
                assert!(j > i);
                let f = m0(a[j][&i] * iq);
                for (&k, &v) in &here {
                    let was = a[j].contains_key(&k);
                    ins(&mut a[j], k, -f * v);
                    let now = a[j].contains_key(&k);
                    if was && !now {
                        assert!(idx[k].remove(&j));
                    } else if !was && now {
                        assert!(idx[k].insert(j));
                    }
                }
            }
            assert!(idx[i].is_empty());
        }
        d
    }
    fn n(v: &Value) -> usize {
        v.as_u64().unwrap() as usize
    }
    pub fn run() {
        let args: Vec<_> = std::env::args().collect();
        let ch = fs::read(&args[1]).unwrap();
        let cs = h(&ch);
        assert_eq!(
            cs,
            "e80d9459229c0407050963cf244effdc425d6acc19c3567fb44d2f320d303004"
        );
        let ids: Vec<_> = (0usize..32).filter(|a| a.count_ones() % 2 == 1).collect();
        let mut seals = vec![];
        let mut map_total = 0;
        let mut eq_checks = 0;
        for j in [1u32, 3, 5, 7] {
            let il = fs::read_to_string(format!("{}/j{j}-index.jsonl", args[2])).unwrap();
            assert_eq!(il.lines().count(), 8);
            let mut found = Set::new();
            for line in il.lines() {
                let p: Value = serde_json::from_str(line).unwrap();
                assert_eq!(n(&p["degree"]), j as usize);
                let g = n(&p["geometry"]);
                let source = n(&p["source"]);
                assert!(found.insert((g, source)));
                let w = match source {
                    1728 => [4, 2, 2, 2, 0],
                    945 => [4, 2, 2, 0, 0],
                    210 => [2, 2, 2, 2, 0],
                    120 => [2, 2, 2, 0, 0],
                    _ => panic!(),
                };
                let raw = fs::read(format!("{}/{}", args[2], p["file"].as_str().unwrap())).unwrap();
                let sha = h(&raw);
                assert_eq!(p["sha"], sha);
                let doc: Value = serde_json::from_slice(&raw).unwrap();
                assert_eq!(doc["highest_weight"], json!(w));
                assert_eq!(doc["literal_creator_slots"], json!(ids));
                assert_eq!(doc["degree"], j);
                assert_eq!(doc["geometry"], g);
                assert_eq!(doc["source"], source);
                assert_eq!(doc["prime"], P0);
                assert_eq!(doc["character_sha"], cs);
                let prefix = format!("Fock1/geom{g} {source} ");
                let chline = std::str::from_utf8(&ch)
                    .unwrap()
                    .lines()
                    .find(|x| x.starts_with(&prefix))
                    .unwrap();
                let co: Vec<usize> =
                    serde_json::from_str(chline.split_once("grades ").unwrap().1).unwrap();
                let k = co[j as usize];
                assert_eq!(doc["expected_nullity"], k);
                let (keys, rows) = eqs(j, g, w, &ids);
                assert_eq!(doc["columns"], keys.len());
                assert_eq!(doc["rows"], rows.len());
                assert_eq!(doc["nnz"], rows.iter().map(|z| z.len()).sum::<usize>());
                assert_eq!(doc["matrix_sha"], h(&serde_json::to_vec(&rows).unwrap()));
                let serial: Vec<_> = keys
                    .iter()
                    .map(|&(m, [a, b, c])| [m as usize, a, b, c])
                    .collect();
                assert_eq!(doc["column_coordinates"], json!(serial));
                let pp: Vec<[usize; 3]> =
                    serde_json::from_value(doc["pivot_order_minor"].clone()).unwrap();
                assert_eq!(pp.len() + k, keys.len());
                assert_eq!(doc["rank"], pp.len());
                let d = minor(&rows, &pp);
                assert_eq!(doc["pivot_order_minor_det"], d);
                assert_ne!(d, 0);
                let piv = pp.iter().map(|x| x[1]).collect::<Set<_>>();
                let free: Vec<_> = (0..keys.len()).filter(|c| !piv.contains(c)).collect();
                let maps = doc["maps"].as_array().unwrap();
                assert_eq!(maps.len(), k);
                assert_eq!(free.len(), k);
                let keyidx: Map<_, _> = serial
                    .iter()
                    .copied()
                    .enumerate()
                    .map(|(i, a)| (a, i))
                    .collect();
                for (i, m) in maps.iter().enumerate() {
                    let f = free[i];
                    assert_eq!(m["free_column"], f);
                    let mut v = Z::new();
                    for r in m["entries"].as_array().unwrap() {
                        let a: [usize; 4] = serde_json::from_value(r[0].clone()).unwrap();
                        let x = r[1].as_i64().unwrap();
                        assert!((1..P0).contains(&x));
                        assert!(v.insert(keyidx[&a], x).is_none());
                    }
                    for &j in &free {
                        assert_eq!(v.get(&j).copied().unwrap_or(0), i64::from(j == f));
                    }
                    for r in &rows {
                        assert_eq!(
                            m0(r.iter()
                                .map(|(j, x)| *x * v.get(j).copied().unwrap_or(0))
                                .sum()),
                            0
                        );
                        eq_checks += 1;
                    }
                }
                map_total += k;
                seals.push(json!({"degree":j,"geometry":g,"source":source,"columns":keys.len(),"rows":rows.len(),"nullity":k,"determinant":d,"sha":sha}));
            }
        }
        assert_eq!(seals.len(), 32);
        assert_eq!(map_total, 46);
        println!(
            "{}",
            json!({"schema":"p05-excited84-prescribed-highest-minor-audit-v1","character_sha":cs,"maps":map_total,"raw_highest_row_dots_checked":eq_checks,"cases":seals,"scope":"read-only verification of the existing producer matrices, no source or physical job"})
        );
    }
    fn jf(x: &Value) -> i64 {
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
        let exact = show(
            &a[2],
            "31258ff955d57f3023f030de301fdf46df34287e576efc35ed24d161bfbb962f",
        );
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
        for i in 0..10 {
            let p: Map<_, _> = exact["bridge"][i]
                .as_array()
                .unwrap()
                .iter()
                .map(|r| {
                    let ss = |u: &Value| -> i64 {
                        let z: Vec<i64> = u
                            .as_array()
                            .unwrap()
                            .iter()
                            .map(|x| x.as_str().unwrap().parse().unwrap())
                            .collect();
                        m0(z[0] * inv(m0(z[1])))
                    };
                    (n(&r[0]), m0(ss(&r[1][0]) + 41224 * ss(&r[1][1])))
                })
                .collect();
            assert_eq!(p, vb[i]);
        }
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
        let index = [1, 3, 5, 7]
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
                for kind in [120, 210, 945, 1728] {
                    let bytes = fs::read(format!("{}/j{degree}-g{g}-s{kind}.json", a[5])).unwrap();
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
                            let x = ss
                                .iter()
                                .fold(x * if parity % 2 == 0 { 1 } else { -1 }, |v, &(_, q)| {
                                    m0(v * q)
                                });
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
            assert!(sealed.is_empty() && meta.is_empty());
            receipts.push(json!({"degree":degree,"sha":hash,"map_ids":cm}));
        }
        assert_eq!(seen, Set::from([1, 3, 5, 7]));
        assert_eq!(
            receipts
                .iter()
                .map(|r| r["map_ids"].as_array().unwrap().len())
                .sum::<usize>(),
            46
        );
        println!(
            "{}",
            json!({"schema":"p05-excited84-native-lowering-independent-termwise-v1","terms":count,"native":receipts,"compiler_output":false,"physical_reads":0})
        );
    }
}
fn main() {
    review::words_run();
}
