mod fr {
    #![allow(dead_code)]
    include!("../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    use std::collections::BTreeSet;
    type K = (u16, Src);
    type G = Map<usize, i64>;
    const PP: i64 = super::MOD;
    const BASE: i64 = super::BASE;
    const MAX_LIVE: usize = 2_000_000;
    const MAX_UPDATES: usize = 100_000_000;
    fn fm(z: i64) -> i64 {
        z.rem_euclid(PP)
    }
    fn mm(x: i128) -> i64 {
        x.rem_euclid(PP as i128) as i64
    }
    fn inv(a: i64) -> i64 {
        let (mut r, mut n, mut s, mut t) = (PP as i128, a as i128, 0i128, 1i128);
        while n != 0 {
            let q = r / n;
            (r, n, s, t) = (n, r - q * n, t, s - q * t);
        }
        assert_eq!(r, 1, "nonunit selected pivot");
        mm(s)
    }
    fn md(q: Q) -> i64 {
        mm((q.0 % PP as i128) * inv(mm(q.1)) as i128)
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
    fn rect(gp: u32, w: W, ids: &[usize], degree: u32) -> (Vec<K>, Vec<G>) {
        let mut mat = Map::<(usize, K), G>::new();
        let mut cols = vec![];
        for mask in 0..=65535u16 {
            if mask.count_ones() != degree {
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
    pub fn lift() {
        let a: Vec<_> = std::env::args().collect();
        assert_eq!(a.len(), 3, "LEAF LEAF_SHA");
        let bytes = fs::read(&a[1]).unwrap();
        assert_eq!(h(&bytes), a[2]);
        let old: Value = serde_json::from_slice(&bytes).unwrap();
        assert_eq!(old["prime"], 65521);
        let j = old["degree"].as_u64().unwrap() as u32;
        let geo = old["geometry"].as_u64().unwrap() as u32;
        let w: W = serde_json::from_value(old["highest_weight"].clone()).unwrap();
        let ids: Vec<_> = (0..32usize).filter(|x| x.count_ones() % 2 == 1).collect();
        assert_eq!(old["literal_creator_slots"], json!(ids));
        let (keys, eq) = rect(geo, w, &ids, j);
        let cols: Vec<_> = keys
            .iter()
            .map(|(m, [a, b, s])| [usize::from(*m), *a, *b, *s])
            .collect();
        assert_eq!(json!(cols), old["column_coordinates"]);
        assert_eq!(eq.len() as u64, old["rows"].as_u64().unwrap());
        if PP == BASE && BASE == 65521 {
            assert_eq!(h(&serde_json::to_vec(&eq).unwrap()), old["matrix_sha"]);
        }
        let cert: Vec<[i64; 3]> = serde_json::from_value(old["pivot_order_minor"].clone()).unwrap();
        let n = keys.len();
        let mut rows = eq.clone();
        let mut indices = vec![BTreeSet::new(); n];
        let mut live = 0usize;
        let mut peak = 0usize;
        let mut updates = 0usize;
        for (i, v) in rows.iter().enumerate() {
            live += v.len();
            for &c in v.keys() {
                indices[c].insert(i);
            }
        }
        let mut piv = vec![];
        let mut det = 1i64;
        let mut fixed = BTreeSet::new();
        for [i, k, old_x] in cert {
            let (i, k) = (i as usize, k as usize);
            let p = std::mem::take(&mut rows[i]);
            let x = p.get(&k).copied().expect("chosen pivot absent");
            if BASE == 65521 {
                assert_eq!(x.rem_euclid(BASE), old_x);
            }
            det = mm(det as i128 * x as i128);
            let v = inv(x);
            for &c in p.keys() {
                assert!(indices[c].remove(&i));
            }
            let r: G = p
                .into_iter()
                .map(|(c, z)| (c, mm(z as i128 * v as i128)))
                .collect();
            let todo: Vec<_> = indices[k].iter().copied().collect();
            for l in todo {
                let col = rows[l][&k];
                live -= rows[l].len();
                for (&c, &w) in &r {
                    let before = rows[l].contains_key(&c);
                    pu(&mut rows[l], c, mm(-(col as i128) * (w as i128)));
                    let after = rows[l].contains_key(&c);
                    if before && !after {
                        assert!(indices[c].remove(&l));
                    }
                    if !before && after {
                        assert!(indices[c].insert(l));
                    }
                }
                live += rows[l].len();
                peak = peak.max(live);
                updates += r.len();
                assert!(peak <= MAX_LIVE && updates <= MAX_UPDATES);
            }
            assert!(indices[k].is_empty());
            assert!(fixed.insert(k));
            piv.push((k, r));
        }
        if BASE == 65521 {
            assert_eq!(
                det.rem_euclid(BASE),
                old["pivot_order_minor_det"].as_i64().unwrap()
            );
        }
        // Same coordinate-normalized graph. No new eigenspace choice.
        let mut maps = vec![];
        for (z, leaf) in old["maps"].as_array().unwrap().iter().enumerate() {
            let free = leaf["free_column"].as_u64().unwrap() as usize;
            assert_eq!(free, (0..n).filter(|x| !fixed.contains(x)).nth(z).unwrap());
            let mut values = vec![0; n];
            values[free] = 1;
            for (k, row) in piv.iter().rev() {
                values[*k] = mm(-row
                    .iter()
                    .filter(|(i, _)| *i != k)
                    .map(|(i, q)| i128::from(*q) * i128::from(values[*i]))
                    .sum::<i128>());
            }
            assert!(eq.iter().all(|r| {
                mm(r.iter()
                    .map(|(c, x)| i128::from(*x) * i128::from(values[*c]))
                    .sum())
                    == 0
            }));
            if BASE == 65521 {
                let red: Vec<_> = cols
                    .iter()
                    .zip(values.iter())
                    .filter_map(|(k, v)| {
                        let y = v % BASE;
                        (y != 0).then_some(json!([k, y]))
                    })
                    .collect();
                assert_eq!(json!(red), leaf["entries"]);
            }
            let out: Vec<_> = cols
                .iter()
                .zip(values)
                .filter_map(|(k, v)| (v != 0).then_some(json!([k, v])))
                .collect();
            maps.push(json!({"map_id":leaf["map_id"],"free_column":free,"entries":out}));
        }
        println!(
            "{}",
            json!({"modulus":PP,"base":BASE,"leaf":a[2],"degree":j,"geometry":geo,"source":old["source"],"pivot_det":det,"pivot_count":piv.len(),"updates":updates,"peak":peak,"maps":maps,"physical_reads":0})
        );
    }
}
fn main() {
    fr::lift();
}
