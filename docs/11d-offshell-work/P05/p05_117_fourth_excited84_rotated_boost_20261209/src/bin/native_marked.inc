fn fracexcited84(v: &Value) -> i64 {
    let s: Vec<i64> = v
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_str().unwrap().parse().unwrap())
        .collect();
    assert_eq!(s.len(), 3);
    assert_ne!(fm(s[2]), 0);
    fm(fm(s[0] + 41224 * s[1]) * pow(fm(s[2]), PP - 2))
}
pub fn marked_native() {
    use std::{
        io::{BufWriter, Write},
        path::Path,
    };
    let a: Vec<_> = std::env::args().collect();
    assert!(
        [8, 9].contains(&a.len()),
        "--native MARKED_WORDS CHECKED_CREATOR CHECKED_GEOMETRY GAMMA HIGHEST_DIR OUT_DIR [GRADE]"
    );
    let verify = |path: &str, sha: &str| {
        let bytes = fs::read(path).unwrap();
        assert_eq!(h(&bytes), sha);
        bytes
    };
    let f: Value = serde_json::from_slice(&verify(
        &a[2],
        "5787905a38873c378f822962f46b5aa1ac51a54e417b30d0505585ce2062cd1f",
    ))
    .unwrap();
    let c: Value = serde_json::from_slice(&verify(
        &a[3],
        "2a1929cb157ecc68f9ad600aa81d1c7efbb2a7b4de2a487a04187bcced20d49e",
    ))
    .unwrap();
    let g: Value = serde_json::from_slice(&verify(
        &a[4],
        "6f96e2a158e7cdfefe27b87eaf4e34053cc92809befadadab2cc938558bb8b78",
    ))
    .unwrap();
    let raw = verify(
        &a[5],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    let vb_sp = |name: &str| {
        g[name]
            .as_array()
            .unwrap()
            .iter()
            .map(|rows| {
                rows.as_array()
                    .unwrap()
                    .iter()
                    .map(|r| (r[0].as_u64().unwrap() as usize, fracexcited84(&r[1])))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let (vb, sp) = (vb_sp("vector_bridge"), vb_sp("spin_bridge"));
    assert_eq!((vb.len(), sp.len()), (10, 32));
    assert_eq!(g["native_spin_vacuum_p_sign"], 1);
    let word_db: Map<usize, Vec<(Vec<usize>, i64)>> = f["branches"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| {
            (
                x["kind"].as_u64().unwrap() as usize,
                x["lowering_words"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|r| {
                        (
                            serde_json::from_value(r[0].clone()).unwrap(),
                            fracexcited84(&r[1]),
                        )
                    })
                    .collect(),
            )
        })
        .collect();
    assert_eq!(word_db.keys().copied().collect::<Vec<_>>(), [120,210,945,1728,4312,8085,14784,28160,42120,81081]);
    let ids: Vec<_> = (0..32usize).filter(|x| x.count_ones() % 2 == 1).collect();
    let sb: Map<usize, (usize, i64)> = c["single_creator"]["one_creator_columns"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| {
            assert_eq!(r[1].as_array().unwrap().len(), 1);
            (
                r[0].as_u64().unwrap() as usize,
                (
                    r[1][0][0].as_u64().unwrap() as usize,
                    fm(41224 * fracexcited84(&r[1][0][1])),
                ),
            )
        })
        .collect();
    assert_eq!(sb.keys().copied().collect::<Vec<_>>(), ids);
    let nat: Vec<Vec<Vec<(usize, i64)>>> = (0..11)
        .map(|v| {
            (0..32)
                .map(|i| {
                    (0..32)
                        .filter_map(|j| {
                            let at = 72 + 2 * (1024 * v + 32 * i + j);
                            let n = i16::from_le_bytes(raw[at..at + 2].try_into().unwrap()) as i64
                                * if (1..=5).contains(&v) { 2 } else { 1 };
                            (n != 0).then_some((j, n))
                        })
                        .collect()
                })
                .collect()
        })
        .collect();
    let pd = |a| match a {
        1 => -2,
        6 => 1,
        _ => 0,
    };
    let directory = Path::new(&a[6]);
    let out = Path::new(&a[7]);
    assert!(out.is_dir());
    let only = a.get(8).map(|a| a.parse::<usize>().unwrap());
    for j in [1, 3, 5, 7] {
        if only.is_some_and(|v| v != j) {
            continue;
        }
        let mut rows = vec![];
        let mut maps = vec![];
        let mut checks = 0;
        let case = fs::read_to_string(directory.join(format!("j{j}-index.jsonl"))).unwrap();
        assert_eq!(case.lines().count(), 20);
        for l in case.lines() {
            let pin: Value = serde_json::from_str(l).unwrap();
            let b = fs::read(directory.join(pin["file"].as_str().unwrap())).unwrap();
            assert_eq!(h(&b), pin["sha"].as_str().unwrap());
            let src: Value = serde_json::from_slice(&b).unwrap();
            let geo = src["geometry"].as_u64().unwrap();
            assert!([0, 1].contains(&geo));
            let eps = if geo == 0 { 1 } else { -1 };
            let kind = src["source"].as_u64().unwrap() as usize;
            assert_eq!(src["degree"], j);
            for map in src["maps"].as_array().unwrap() {
                let id = map["map_id"].as_str().unwrap();
                let top: Map<K, i64> = map["entries"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|r| {
                        let [m, a, b, s]: [usize; 4] =
                            serde_json::from_value(r[0].clone()).unwrap();
                        ((m as u16, [a, b, s]), r[1].as_i64().unwrap())
                    })
                    .collect();
                let mut p = Map::new();
                for (word, coeff) in &word_db[&kind] {
                    let mut z = top.clone();
                    for &root in word {
                        let mut w = Map::new();
                        for (k, x) in z {
                            for (k2, y) in act(k, root, false, &ids) {
                                pu(&mut w, k2, x * y);
                            }
                        }
                        z = w;
                    }
                    for (k, x) in z {
                        pu(&mut p, k, x * coeff);
                    }
                }
                let mut rotated=Map::new();
                for (k,x) in p {for (nf,mul) in [(4,41224),(9,-82448)]{for (l,y) in act_literal(k,5,nf,&ids){pu(&mut rotated,l, fm(x*y)*mul);}}}
                let p=rotated;
                let mut nt = Map::<[usize; 4], i64>::new();
                for ((mask, [i, k, s]), v) in p {
                    let (mut nm, mut x) = (0usize, v);
                    for (b, &creator) in ids.iter().enumerate() {
                        if (mask >> b) & 1 == 0 {
                            continue;
                        }
                        let (slot, y) = sb[&creator];
                        assert_eq!(nm >> slot & 1, 0);
                        x = fm(x
                            * y
                            * if (nm >> (slot + 1)).count_ones() % 2 == 0 {
                                1
                            } else {
                                -1
                            });
                        nm |= 1 << slot;
                    }
                    assert_eq!(nm.count_ones(), j as u32);
                    for &(a, y) in &vb[i] {
                        for &(b, z) in &vb[k] {
                            if let Some((a, b, sign)) = wedge(a, b) {
                                for &(ss, v) in &sp[s] {
                                    pu(
                                        &mut nt,
                                        [nm, a, b, ss],
                                        fm(fm(fm(x * y) * z) * v) * md(sign),
                                    );
                                }
                            }
                        }
                    }
                }
                let (mut ip, mut tau, mut gp) = (Map::new(), Map::new(), Map::new());
                for (&[m, a, b, s], &x) in &nt {
                    pu(&mut ip, (m, b, s), x * pd(a));
                    pu(&mut ip, (m, a, s), -x * pd(b));
                    for &(k, c) in &nat[a][s] {
                        pu(&mut tau, (m, b, k), x * c);
                    }
                    for &(k, c) in &nat[b][s] {
                        pu(&mut tau, (m, a, k), -x * c);
                    }
                    for &(k, c) in &nat[1][s] {
                        pu(&mut gp, (m, a, b, k), x * c);
                    }
                    for &(k, c) in &nat[6][s] {
                        pu(&mut gp, (m, a, b, k), -2 * x * c);
                    }
                    pu(&mut gp, (m, a, b, s), -2 * eps * 41224 * x);
                }
                assert!(
                    ip.is_empty() && tau.is_empty() && gp.is_empty(),
                    "geometry failed on {id}"
                );
                checks += nt.len();
                maps.push(json!({"map_id":id,"terms":nt.len(),"epsilon":eps,"highest_sha":h(&b)}));
                for ([m, a, b, s], v) in nt {
                    rows.push((id.to_string(), eps, m, a, b, s, v));
                }
            }
        }
        rows.sort();
        assert_eq!(
            maps.len(),
            match j {
                1 => 4,
                3 => 16,
                5 => 30,
                7 => 40,
                _ => panic!(),
            }
        );
        let path = out.join(format!("j{j}-native.tsv"));
        let tmp = out.join(format!(".j{j}-native.tsv.tmp"));
        {
            let mut o = BufWriter::new(fs::File::create_new(&tmp).unwrap());
            writeln!(o, "map_id\tepsilon\tpair_mask\ta\tb\tspin\tresidue").unwrap();
            for (id, e, m, a, b, s, x) in rows {
                writeln!(o, "{id}\t{e}\t{m}\t{a}\t{b}\t{s}\t{x}").unwrap();
            }
            o.flush().unwrap();
        }
        assert!(!path.exists());
        fs::rename(tmp, &path).unwrap();
        let b = fs::read(&path).unwrap();
        let receipt = json!({"schema":"p05-fourth-excited84-rotated-boost-minus4-native-mod65521-v1","degree":j,"prime":PP,"sha":h(&b),"maps":maps,"native_gamma_trace_p_and_chirality_entries_checked":checks,"creator_mark":"c times archived odd one-creator bridge (once per creator)","basis_lift":"literal modular reductions of unit-minor split highest frame and exact marked input words","physical_reads":0,"source_operation":"c R(Y1,X5)-2c R(Y1,Y5) on the entire lowered exterior creator tensor geometric map"});
        fs::write(
            out.join(format!("j{j}-native.json")),
            serde_json::to_vec(&receipt).unwrap(),
        )
        .unwrap();
        println!("{receipt}");
    }
}
