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
            "da81050c24859a70f458ae7e1152e499b42c6033b5aa3605cb238e5ff3892b1d"
        );
        let ids: Vec<_> = (0usize..32).filter(|a| a.count_ones() % 2 == 1).collect();
        let mut seals = vec![];
        let mut map_total = 0;
        let mut eq_checks = 0;
        for j in [0u32, 2, 4, 6, 8] {
            let il = fs::read_to_string(format!("{}/j{j}-index.jsonl", args[2])).unwrap();
            assert_eq!(il.lines().count(), if j == 8 { 16 } else { 32 });
            let mut found = Set::new();
            for line in il.lines() {
                let p: Value = serde_json::from_str(line).unwrap();
                assert_eq!(n(&p["degree"]), j as usize);
                let g = n(&p["geometry"]);
                let source = n(&p["source"]);
                let sign = p["source_last_weight"].as_i64().unwrap() as i32;
                assert!([-1, 1].contains(&sign));
                assert!(found.insert((g, source, sign)));
                let w = match source {
                    144 => [3, 1, 1, 1, sign],
                    560 => [3, 3, 1, 1, sign],
                    720 => [5, 1, 1, 1, sign],
                    3696 => [5, 3, 1, 1, sign],
                    2640 => [7, 1, 1, 1, sign],
                    15120 => [7,3,1,1,sign], 7920=>[9,1,1,1,sign], 48048=>[9,3,1,1,sign],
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
                let prefix = format!("Fock1/geom{g} {source} {w:?} ");
                let chline = std::str::from_utf8(&ch)
                    .unwrap()
                    .lines()
                    .find(|x| x.starts_with(&prefix))
                    .unwrap();
                let co: Vec<usize> =
                    serde_json::from_str(chline.split_once("grades ").unwrap().1).unwrap();
                let k = co[j as usize];
                assert_eq!(doc["expected_nullity"], k);
                if [144,560,720,3696,2640,15120].contains(&source) {
                    let prev: Value = serde_json::from_slice(&fs::read(&args[3]).unwrap()).unwrap();
                    assert_eq!(h(&fs::read(&args[3]).unwrap()),"573028627636fb950d5dec690130e254c224a504f50cf51a04121ae820541fd4");
                    let hits: Vec<_> = prev["cases"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .filter(|r| {
                            r["degree"] == j
                                && r["geometry"] == g
                                && r["source"] == source
                                && (r["source_last_weight"]==sign || r["sign"]==sign)
                        })
                        .collect();
                    assert_eq!(hits.len(), 1);
                    let inherited=hits[0]["authenticated_prior_leaf"].is_string();assert_eq!(hits[0][if inherited {"authenticated_prior_leaf"} else {"sha"}],sha);
                    assert_eq!(hits[0]["nullity"], k);
                    assert!(inherited || hits[0]["determinant"].as_u64().unwrap()>0);
                    seals.push(json!({"degree":j,"geometry":g,"source":source,"sign":sign,"nullity":k,"authenticated_prior_leaf":sha}));
                    map_total += k;
                    continue;
                }
                assert_eq!(doc["character_sha"], cs);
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
                seals.push(json!({"degree":j,"geometry":g,"source":source,"source_last_weight":sign,"columns":keys.len(),"rows":rows.len(),"nullity":k,"determinant":d,"sha":sha}));
            }
        }
        assert_eq!(seals.len(), 144);
        assert_eq!(map_total, 139);
        println!(
            "{}",
            json!({"schema":"p05-157696-prescribed-highest-minor-audit-v1","character_sha":cs,"maps":map_total,"raw_highest_row_dots_checked":eq_checks,"cases":seals,"scope":"read-only verification of the existing producer matrices, no source or physical job"})
        );
    }
}
fn main() {
    review::run();
}
