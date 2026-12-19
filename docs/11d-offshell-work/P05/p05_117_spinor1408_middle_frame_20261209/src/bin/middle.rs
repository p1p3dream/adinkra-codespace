mod fr {
    #![allow(dead_code)]
    include!("../../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    use std::collections::BTreeSet;
    type K = (u16, Src);
    type G = Map<usize, i64>;
    const PP: i64 = P as i64;
    const MAX_LIVE: usize = 2_000_000;
    const MAX_UPDATES: usize = 100_000_000;
    fn fm(z: i64) -> i64 {
        z.rem_euclid(PP)
    }
    fn pow(mut z: i64, mut n: i64) -> i64 {
        let mut x = 1;
        while n > 0 {
            if n & 1 != 0 {
                x = fm(x * z);
            }
            z = fm(z * z);
            n >>= 1;
        }
        x
    }
    fn md(q: Q) -> i64 {
        assert_ne!(q.1 % P, 0);
        fm((q.0 as i64) * pow(fm(q.1 as i64), PP - 2))
    }
    fn pu<T: Ord>(a: &mut Map<T, i64>, k: T, x: i64) {
        let y = fm(a.get(&k).copied().unwrap_or(0) + x);
        if y == 0 {
            a.remove(&k);
        } else {
            a.insert(k, y);
        }
    }
    fn act(x: K, r: usize, up: bool, ids: &[usize]) -> Map<K, i64> {
        let (mask, g) = x;
        let mut z = Map::new();
        let (e, f) = root(r, up);
        for (g2, c) in roots(g, r, up) {
            pu(&mut z, (mask, g2), md(c));
        }
        for (j, &v) in ids.iter().enumerate() {
            if mask >> j & 1 == 0 {
                continue;
            }
            if let Some((t, c)) = ss(v, e, f) {
                let k = ids.binary_search(&t).unwrap();
                let n = mask ^ (1 << j);
                if n & (1 << k) == 0 {
                    let sg = sign(
                        ((mask & ((1 << j) - 1)).count_ones() + (n & ((1 << k) - 1)).count_ones())
                            as u32,
                    );
                    pu(&mut z, (n | (1 << k), g), md(c * sg));
                }
            }
        }
        z
    }
    fn rect(gp: u32, w: W, ids: &[usize]) -> (Vec<K>, Vec<G>) {
        let mut mat = Map::<(usize, K), G>::new();
        let mut cols = vec![];
        for mask in 0..=65535u16 {
            if mask.count_ones() != 8 {
                continue;
            }
            let ww: W = std::array::from_fn(|i| {
                ids.iter()
                    .enumerate()
                    .filter(|(b, _)| mask >> b & 1 != 0)
                    .map(|(_, x)| sw(*x)[i])
                    .sum()
            });
            for a in 0..10 {
                for b in a + 1..10 {
                    for s in 0..32usize {
                        if s.count_ones() % 2 != gp {
                            continue;
                        }
                        let g = [a, b, s];
                        let u = suw(g);
                        if (0..5).any(|i| ww[i] + u[i] != w[i]) {
                            continue;
                        }
                        let idx = cols.len();
                        cols.push((mask, g));
                        for ((k, l), c) in tr(g) {
                            pu(mat.entry((0, (mask, [k, 0, l]))).or_default(), idx, md(c));
                        }
                        for r in 0..5 {
                            for (x, c) in act((mask, g), r, true, ids) {
                                pu(mat.entry((r + 1, x)).or_default(), idx, c);
                            }
                        }
                    }
                }
            }
        }
        (cols, mat.into_values().collect())
    }
    fn solve(mut rows: Vec<G>, n: usize, k: usize) -> (Vec<(usize, usize, i64, G)>, usize, usize) {
        let mut index = vec![BTreeSet::new(); n];
        let mut size = BTreeSet::new();
        let mut live = 0;
        let mut high = 0;
        let mut ops = 0;
        let mut p = vec![];
        for (i, r) in rows.iter().enumerate() {
            if r.is_empty() {
                continue;
            }
            live += r.len();
            size.insert((r.len(), i));
            for &c in r.keys() {
                index[c].insert(i);
            }
        }
        while let Some(&(_, i)) = size.first() {
            let row = std::mem::take(&mut rows[i]);
            size.remove(&(row.len(), i));
            let (&c, &x) = row
                .iter()
                .min_by_key(|(c, _)| (index[**c].len(), **c))
                .unwrap();
            for &j in row.keys() {
                assert!(index[j].remove(&i));
            }
            let others: Vec<_> = index[c].iter().copied().collect();
            let inv = pow(x, PP - 2);
            let r: G = row.into_iter().map(|(j, y)| (j, fm(y * inv))).collect();
            for j in others {
                let old = &mut rows[j];
                assert!(size.remove(&(old.len(), j)));
                let x = old[&c];
                live -= old.len();
                for (&b, &v) in &r {
                    let before = old.contains_key(&b);
                    pu(old, b, -x * v);
                    let after = old.contains_key(&b);
                    if before && !after {
                        assert!(index[b].remove(&j));
                    } else if !before && after {
                        assert!(index[b].insert(j));
                    }
                }
                live += old.len();
                ops += r.len();
                high = high.max(live);
                assert!(
                    live <= MAX_LIVE && ops <= MAX_UPDATES,
                    "fill cap after {} pivots, {live} entries {ops} updates",
                    p.len()
                );
                if !old.is_empty() {
                    size.insert((old.len(), j));
                }
            }
            assert!(index[c].is_empty());
            p.push((i, c, x, r));
            if p.len() % 1000 == 0 {
                eprintln!(
                    "pivots={} live={} peak={} updates={}",
                    p.len(),
                    live,
                    high,
                    ops
                );
            }
            assert!(p.len() <= n - k);
        }
        assert_eq!(p.len(), n - k);
        (p, high, ops)
    }
    fn show<const N: usize>(z: &Map<[usize; N], i64>) -> Value {
        json!(
            z.iter()
                .map(|(a, x)| json!([a.as_slice(), x]))
                .collect::<Vec<_>>()
        )
    }
    pub fn go() {
        let a: Vec<_> = std::env::args().collect();
        let prices = fs::read(&a[1]).unwrap();
        assert_eq!(
            h(&prices),
            "a1f0252d12407c7717efbd7c787e98276ac039336e0c6d9ef75d3eabd1e45e3f"
        );
        let price: Value = serde_json::from_slice(&prices).unwrap();
        let cert_raw = fs::read(&a[2]).unwrap();
        let cert: Value = serde_json::from_slice(&cert_raw).unwrap();
        assert_eq!(
            h(&cert_raw),
            "2a1929cb157ecc68f9ad600aa81d1c7efbb2a7b4de2a487a04187bcced20d49e"
        );
        let frac = |q: &Value| {
            let v: Vec<i64> = q
                .as_array()
                .unwrap()
                .iter()
                .map(|u| u.as_str().unwrap().parse().unwrap())
                .collect();
            assert_eq!(v.len(), 3);
            assert_ne!(fm(v[2]), 0);
            fm(fm(v[0] + 41224 * v[1]) * pow(v[2], PP - 2))
        };
        let sb: Map<usize, (usize, i64)> = cert["single_creator"]["one_creator_columns"]
            .as_array()
            .unwrap()
            .iter()
            .map(|r| {
                (
                    r[0].as_u64().unwrap() as usize,
                    (
                        r[1][0][0].as_u64().unwrap() as usize,
                        fm(41224 * frac(&r[1][0][1])),
                    ),
                )
            })
            .collect();
        let geo_raw = fs::read(&a[3]).unwrap();
        let gb: Value = serde_json::from_slice(&geo_raw).unwrap();
        assert_eq!(
            h(&geo_raw),
            "6f96e2a158e7cdfefe27b87eaf4e34053cc92809befadadab2cc938558bb8b78"
        );
        let bridge = |name: &str| {
            gb[name]
                .as_array()
                .unwrap()
                .iter()
                .map(|r| {
                    r.as_array()
                        .unwrap()
                        .iter()
                        .map(|q| (q[0].as_u64().unwrap() as usize, frac(&q[1])))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        };
        let (vb, sp) = (bridge("vector_bridge"), bridge("spin_bridge"));
        let ids: Vec<_> = (0..32usize).filter(|x| x.count_ones() % 2 == 1).collect();
        fs::create_dir_all(&a[4]).unwrap();
        for case in price["cases"].as_array().unwrap() {
            let m = |n: &str| case[n].as_u64().unwrap() as usize;
            if m("degree") != 8 || m("geometry") != 0 || m("expected_highest_nullity") == 0 {
                continue;
            }
            let (gp, kind, chi, k) = (
                m("geometry"),
                m("source"),
                m("chirality"),
                m("expected_highest_nullity"),
            );
            if a.get(5).is_some_and(|x| *x != format!("{gp}-{kind}")) {
                continue;
            }
            let (top, pr) = projection(kind, chi as u32);
            let pb = pab(pr.clone(), top);
            assert_eq!(src_apply(&pb, top), pr);
            let (keys, eq) = rect(gp as u32, suw(top), &ids);
            assert_eq!(keys.len(), m("columns"));
            assert_eq!(eq.len(), m("rows"));
            assert_eq!(eq.iter().map(|r| r.len()).sum::<usize>(), m("nnz"));
            let mut digest = Sha256::new();
            for (i, r) in eq.iter().enumerate() {
                for (j, x) in r {
                    digest.update((i as u32).to_le_bytes());
                    digest.update((*j as u32).to_le_bytes());
                    digest.update((*x as u32).to_le_bytes());
                }
            }
            let matrix_sha = format!("{:x}", digest.finalize());
            let (ps, hi, ops) = solve(eq.clone(), keys.len(), k);
            let fixed: BTreeSet<_> = ps.iter().map(|x| x.1).collect();
            let mut results = vec![];
            let mut proof = vec![];
            for f in (0..keys.len()).filter(|i| !fixed.contains(i)) {
                let mut z = Map::from([(f, 1)]);
                for (_, j, _, r) in ps.iter().rev() {
                    let x = r
                        .iter()
                        .filter(|(b, _)| *b != j)
                        .map(|(i, v)| *v * z.get(i).copied().unwrap_or(0))
                        .sum::<i64>();
                    pu(&mut z, *j, -x);
                }
                assert!(eq.iter().all(|r| {
                    fm(r.iter()
                        .map(|(i, v)| *v * z.get(i).copied().unwrap_or(0))
                        .sum())
                        == 0
                }));
                let lit: Map<K, i64> = z.iter().map(|(&i, &v)| (keys[i], v)).collect();
                let mut p = Map::new();
                for (w, &c) in &pb {
                    let mut stage = lit.clone();
                    for &r in w {
                        let mut next = Map::new();
                        for (&k, &v) in &stage {
                            for (k, x) in act(k, r, false, &ids) {
                                pu(&mut next, k, v * x);
                            }
                        }
                        stage = next;
                    }
                    let factor = fm(md(c) * if kind == 560 { 41224 } else { 1 });
                    for (k, x) in stage {
                        pu(&mut p, k, x * factor);
                    }
                }
                assert!(!p.is_empty());
                let mut nt = Map::<[usize; 4], i64>::new();
                let mut trace = Map::new();
                for (&(mask, [i, j, s]), &v) in &p {
                    for ((a, b), c) in tr([i, j, s]) {
                        pu(&mut trace, (mask, a, b), md(c) * v);
                    }
                    let mut nmask = 0usize;
                    let mut x = v;
                    for (t, &id) in ids.iter().enumerate() {
                        if mask >> t & 1 != 0 {
                            let (k, y) = sb[&id];
                            x = fm(x
                                * y
                                * if (nmask >> (k + 1)).count_ones() % 2 == 0 {
                                    1
                                } else {
                                    -1
                                });
                            nmask |= 1 << k;
                        }
                    }
                    assert_eq!(nmask.count_ones(), 8);
                    for &(a, y) in &vb[i] {
                        for &(b, z) in &vb[j] {
                            if let Some((a, b, t)) = wedge(a, b) {
                                for &(s, w) in &sp[s] {
                                    pu(
                                        &mut nt,
                                        [nmask, a, b, s],
                                        fm(fm(fm(x * y) * z) * w) * md(t),
                                    );
                                }
                            }
                        }
                    }
                }
                assert!(trace.is_empty());
                assert!(!nt.is_empty());
                proof.push(json!({"free":f,"highest":lit.iter().map(|(k,x)|json!([k,x])).collect::<Vec<_>>(),"abstract_vstar":p.iter().map(|(k,x)|json!([k,x])).collect::<Vec<_>>() }));
                results.push(json!({"free":f,"map_id":format!("j8-g{gp}-s{kind}-k{}",results.len()),"epsilon":if gp==0{1}else{-1},"entry_format":["octet_mask","a","b","spin","residue"],"entries":show(&nt)}));
            }
            let determinant = ps.iter().fold(1, |d, (_, _, x, _)| fm(d * x));
            assert_ne!(determinant, 0);
            let j = json!({"schema":"p05-spinor1408-native-middle-grade8-source-v1","prime":P,"c_mod65521":41224,"geometry":gp,"source_kind":kind,"source_chirality":chi,"kernel_lift":"exact independent character upper bound and modular unit minor; canonical residue basis lifts over the local ring","price_sha":h(&prices),"creator_sha":h(&cert_raw),"geom_sha":h(&geo_raw),"matrix_sha_le_u32_row_column_residue":matrix_sha,"pivot_order_minor_determinant":determinant,"matrix_rows":eq.len(),"matrix_cols":keys.len(),"unit_minor":ps.iter().map(|(i,c,x,_)|json!([i,c,x])).collect::<Vec<_>>(),"peak_live_terms":hi,"field_updates":ops,"kernel":proof,"maps":results});
            let f = format!("{}/{gp}-{kind}.json", a[4]);
            let t = format!("{f}.tmp");
            fs::write(&t, serde_json::to_vec(&j).unwrap()).unwrap();
            fs::rename(t, f).unwrap();
            eprintln!("sealed middle grade8 g{gp} {kind}: {k} maps, {ops} updates, {hi} peak");
        }
    }
}
fn main() {
    fr::go();
}
