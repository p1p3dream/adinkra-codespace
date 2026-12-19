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

    pub fn solve_roster() {
        let a: Vec<_> = std::env::args().collect();
        assert!(
            [3, 4].contains(&a.len()),
            "CHARACTER_RESULTS OUTPUT_DIR [GRADE]"
        );
        let char_bytes = fs::read(&a[1]).unwrap();
        let h7150 = "d8870f4665ba2216b218d421cf471bafad62c3b37755f0ebe4ac3bff543bd627";
        let h15400 = "7558d73d3a87837475f037131bff08565efff11653dd8b0e29d607aff949c140";
        let ch = h(&char_bytes);
        assert!(ch == h7150 || ch == h15400);
        let small = ch == h7150;
        let c = std::str::from_utf8(&char_bytes).unwrap();
        let ids: Vec<_> = (0..32usize).filter(|x| x.count_ones() % 2 == 1).collect();
        assert_eq!(ids.len(), 16);
        let out = std::path::Path::new(&a[2]);
        assert!(out.is_dir());
        let dry = std::env::var_os("P05_PRICE_ONLY").is_some();
        let only = a.get(3).map(|a| a.parse::<u32>().unwrap());
        let mut records = vec![];
        for degree in [1u32, 3, 5, 7] {
            if only.is_some_and(|x| x != degree) {
                continue;
            }
            for gp in 0..2 {
                for (kind, w) in if small {
                    [
                        (54, [4, 0, 0, 0, 0]),
                        (320, [4, 2, 0, 0, 0]),
                        (770, [4, 4, 0, 0, 0]),
                        (210, [6, 0, 0, 0, 0]),
                        (1386, [6, 2, 0, 0, 0]),
                        (4410, [6, 4, 0, 0, 0]),
                    ]
                } else {
                    [
                        (120, [2, 2, 2, 0, 0]),
                        (210, [2, 2, 2, 2, 0]),
                        (945, [4, 2, 2, 0, 0]),
                        (1728, [4, 2, 2, 2, 0]),
                        (4312, [6, 2, 2, 0, 0]),
                        (8085, [6, 2, 2, 2, 0]),
                    ]
                } {
                    let prefix = format!("Fock1/geom{gp} {kind} ");
                    let line = c.lines().find(|l| l.starts_with(&prefix)).unwrap();
                    let grades: Vec<usize> =
                        serde_json::from_str(line.split_once("grades ").unwrap().1).unwrap();
                    let expected = grades[degree as usize];
                    include!("reuse.inc");
                    let (keys, eq) = rect(gp, w, &ids, degree);
                    let nnz = eq.iter().map(|r| r.len()).sum::<usize>();
                    assert!(nnz <= MAX_LIVE);
                    if dry {
                        println!(
                            "{}",
                            json!({"degree":degree,"geometry":gp,"source":kind,"maps":expected,"columns":keys.len(),"rows":eq.len(),"nnz":nnz})
                        );
                        continue;
                    }
                    let eq_bytes = serde_json::to_vec(&eq).unwrap();
                    let (ps, hi, ops) = solve(eq.clone(), keys.len(), expected);
                    let fixed: BTreeSet<_> = ps.iter().map(|p| p.1).collect();
                    let det = ps.iter().fold(1, |x, p| fm(x * p.2));
                    assert_ne!(det, 0);
                    let mut maps = vec![];
                    for f in (0..keys.len()).filter(|i| !fixed.contains(i)) {
                        let mut z = Map::from([(f, 1)]);
                        for (_, j, _, r) in ps.iter().rev() {
                            let x = r
                                .iter()
                                .filter(|(b, _)| **b != *j)
                                .map(|(i, v)| *v * z.get(i).copied().unwrap_or(0))
                                .sum::<i64>();
                            pu(&mut z, *j, -x);
                        }
                        assert_eq!(
                            z.iter()
                                .filter(|(i, _)| !fixed.contains(i))
                                .map(|(&i, &v)| (i, v))
                                .collect::<Map<_, _>>(),
                            Map::from([(f, 1)])
                        );
                        assert!(eq.iter().all(|r| {
                            fm(r.iter()
                                .map(|(i, v)| *v * z.get(i).copied().unwrap_or(0))
                                .sum())
                                == 0
                        }));
                        let terms: Vec<_> = z
                            .iter()
                            .map(|(&i, &v)| {
                                let (m, [a, b, s]) = keys[i];
                                json!([[m, a, b, s], v])
                            })
                            .collect();
                        maps.push(json!({"map_id":format!("j{degree}-g{gp}-s{kind}-k{}",maps.len()),"free_column":f,"entries":terms}));
                    }
                    assert_eq!(maps.len(), expected);
                    let leaf = json!({"schema":"p05-new-tower-highest-v1","prime":PP,"degree":degree,"geometry":gp,"source":kind,"highest_weight":w,"physical_creator_sheet":"odd 5-bit masks","literal_creator_slots":ids,"split_vector_order":"X1..X5,Y1..Y5","root_order":"same exact R(a,b) as archived highest solver","coordinate_format":["creator_mask","vector_leg1","vector_leg2","geom_spin_mask"],"character_sha":h(&char_bytes),"matrix_sha":h(&eq_bytes),"rows":eq.len(),"columns":keys.len(),"nnz":nnz,"expected_nullity":expected,"rank":ps.len(),"pivot_order_minor_det":det,"pivot_order_minor":ps.iter().map(|(i,c,x,_)|[*i as i64,*c as i64,*x]).collect::<Vec<_>>(),"column_coordinates":keys.iter().map(|(m,[a,b,s])|[usize::from(*m),*a,*b,*s]).collect::<Vec<_>>(),"maps":maps,"updates":ops,"peak":hi,"qualification":"canonical residues of exact local-rational lift via independent character nullity and Schur unit minor; not a seed evaluation"});
                    let bytes = serde_json::to_vec(&leaf).unwrap();
                    let filename = format!("j{degree}-g{gp}-s{kind}.json");
                    let f = out.join(&filename);
                    let t = out.join(format!(".{filename}.tmp"));
                    assert!(!f.exists());
                    fs::write(&t, &bytes).unwrap();
                    fs::rename(&t, &f).unwrap();
                    let msg = json!({"file":filename,"sha":h(&bytes),"degree":degree,"geometry":gp,"source":kind,"maps":expected,"columns":keys.len(),"rows":eq.len(),"det":det});
                    println!("{msg}");
                    records.push(msg);
                }
            }
        }
        if dry {
            return;
        }
        let k = records
            .iter()
            .map(|r| r["maps"].as_u64().unwrap())
            .sum::<u64>();
        assert_eq!(
            k,
            match only {
                Some(j @ (1 | 3 | 5 | 7)) =>
                    (if small {
                        [2, 8, 13, 16]
                    } else {
                        [4, 16, 26, 29]
                    })[(j / 2) as usize] as u64,
                None =>
                    if small {
                        39
                    } else {
                        75
                    },
                _ => panic!(),
            }
        );
    }
}
fn main() {
    fr::solve_roster();
}
