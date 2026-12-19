mod ward {
    #![allow(dead_code)]
    include!("../../p05_117_spinor1408_vacuum_transport_20261209/src/main.rs");
    use serde_json::Value;
    fn canon(z: &Row) -> Vec<u8> {
        let mut v = vec![];
        for (k, &a) in z {
            assert!((1..P).contains(&a));
            v.extend(k);
            v.extend((a as u16).to_le_bytes());
        }
        v
    }
    fn pos(s: &str) -> Vec<[u8; 3]> {
        s.lines()
            .filter(|x| !x.trim().is_empty() && !x.starts_with('#'))
            .map(|x| {
                let v = x
                    .split_ascii_whitespace()
                    .map(|k| k.parse().unwrap())
                    .collect::<Vec<u16>>();
                let [r, t, u]: [u16; 3] = if v.len() == 3 {
                    v.try_into().unwrap()
                } else {
                    let [r, t, u, m] = v.try_into().unwrap();
                    assert_eq!(m, 65535);
                    [r, t, u]
                };
                assert!([1, 3].contains(&r));
                [r as u8, u8::try_from(t).unwrap(), u8::try_from(u).unwrap()]
            })
            .collect()
    }
    fn check_vac(tab: &Tables, cert: &Value) -> usize {
        assert_eq!(cert["geometric_minus_factor"], json!([1, C]));
        assert_eq!(cert["geometric_plus_factor"], json!([1, f(-C)]));
        let mut rr = Exterior::default();
        for w in 0..=255 {
            assert_eq!(rr.charge(0, w), 1);
        }
        let mut n = 0;
        for (tar, pul, sha) in [
            ("target", "pullback", "phase"),
            ("second_target", "second_pullback", "second_phase"),
        ] {
            let k: Key = serde_json::from_value(cert[tar].clone()).unwrap();
            let want: Key = serde_json::from_value(cert[pul].clone()).unwrap();
            let (kk, s) = tab.center(k);
            assert_eq!(kk, want);
            assert_eq!(s, cert[sha].as_i64().unwrap());
            let (k0, s0) = tab.center(kk);
            assert_eq!(k, k0);
            assert_eq!(f(s * s0), P - 1);
            let top = sg(k[1].count_ones());
            let expected0 = Row::from([(k, f(top))]);
            let expected1 = Row::from([(kk, f(top * C * s))]);
            let mut straight = Row::new();
            let mut center = Row::new();
            for e in [-1, 1] {
                let q = match e {
                    -1 => C,
                    1 => -C,
                    _ => unreachable!(),
                };
                for (z, x) in [(k, f(top * HALF)), (kk, f(top * HALF * -q * s))] {
                    add(&mut straight, z, x);
                    add(&mut center, z, e * x);
                }
            }
            assert_eq!(straight, expected0);
            assert_eq!(center, expected1);
            n += 2;
        }
        n
    }
    pub fn go() {
        let a: Vec<_> = env::args().collect();
        assert!(
            a.len() == 3 || a.len() == 10 || a.len() == 11,
            "TABLES CENTER_CERT [TEMPLATE SHA SITES SHA OLD_SITES OLD_SHA EXPORT [DIRECT_VACUUM_JSON]]"
        );
        let tab_raw = exact(
            &a[1],
            "7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1",
        );
        let tab: Tables = serde_json::from_slice(&tab_raw).unwrap();
        let cr = exact(
            &a[2],
            "b2b7b0973bd6f0e6008eb326d7ba3eff1c3911f918d538f7cd4a4bc5674d60a0",
        );
        let cert: Value = serde_json::from_slice(&cr).unwrap();
        let vac = check_vac(&tab, &cert);
        let (j2, j4, _) = recurrence_control();
        if a.len() == 3 {
            println!(
                "{}",
                json!({"scope":"source-only synthetic and pinned center controls","vacuum_exact_controls":vac,"mask_zero_identity_cases":256,"j2":j2,"j4":j4,"tables_sha":hash(&tab_raw),"center_sha":hash(&cr)})
            );
            return;
        }
        let br = exact(&a[3], &a[4]);
        let sr = exact(&a[5], &a[6]);
        let old = exact(&a[7], &a[8]);
        let mut blocked: BTreeSet<_> = pos(std::str::from_utf8(&old).unwrap())
            .into_iter()
            .collect();
        let sites = pos(std::str::from_utf8(&sr).unwrap());
        assert!(!sites.is_empty() && sites.len() <= 40);
        for s in &sites {
            assert!(blocked.insert(*s), "duplicate or historical point {s:?}");
        }
        let txt = std::str::from_utf8(&br).unwrap();
        let mut lines = txt.lines();
        let head = lines.next().unwrap();
        assert!(
            [
                "map_id\tepsilon\tpair_mask\tw\tderivative\tcoefficient_mod_65521",
                "map_id\tepsilon\tcreator_mask\tw\tderivative\tcoefficient_mod_65521",
                "residual_id\tepsilon\tcreator_mask\tw\tderivative\tcoefficient_mod_65521"
            ]
            .contains(&head)
        );
        let mut entries = Map::<String, Map<(usize, u16, u8, i64), i64>>::new();
        let mut degree = BTreeSet::new();
        let mut n = 0;
        for l in lines.filter(|l| !l.is_empty()) {
            let (id, u) = l.split_once('\t').unwrap();
            assert!(
                id.bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
                    && !id.is_empty()
            );
            let [eps, m, w, d, x] = u
                .split('\t')
                .map(|v| v.parse::<i64>().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            assert!(
                [-1, 1].contains(&eps)
                    && (0..256).contains(&w)
                    && (-1..9).contains(&d)
                    && (1..P).contains(&x)
            );
            let m = u16::try_from(m).unwrap();
            assert!([0, 2, 4, 6, 8].contains(&m.count_ones()));
            degree.insert(m.count_ones());
            let z = entries.entry(id.to_string()).or_default();
            let key = (usize::from(eps > 0), m, w as u8, d);
            assert!(z.insert(key, x).is_none(), "noncanonical duplicate");
            n += 1;
        }
        assert_eq!(
            entries.keys().map(String::as_str).collect::<Vec<_>>(),
            ["f0", "f1"]
        );
        assert_eq!(entries["f0"].len(), 250769);
        assert_eq!(entries["f1"].len(), 250691);
        assert!(degree.contains(&0) && degree.len() > 1);
        assert!(n <= 1_000_000);
        let direct = if let Some(p) = a.get(10) {
            let bytes = exact(
                p,
                "085632ee44d2b0fc1f8c41c4436df145e070a5980a88e53ae25b6c154ba99906",
            );
            let k: Value = serde_json::from_slice(&bytes).unwrap();
            assert_eq!(k["template_sha"], a[4].as_str());
            assert_eq!(k["columns"][0], "vac:straight");
            assert_eq!(k["columns"][1], "vac:center");
            let v: Map<String, [i64; 2]> = k["kernel"]
                .as_array()
                .unwrap()
                .iter()
                .enumerate()
                .map(|(i, row)| {
                    (
                        format!("f{i}"),
                        [row[0].as_i64().unwrap(), row[1].as_i64().unwrap()],
                    )
                })
                .collect();
            assert!(v.keys().eq(entries.keys()));
            Some(v)
        } else {
            None
        };
        let dir = std::path::Path::new(&a[9]);
        fs::create_dir(dir).unwrap();
        let mut rr = Exterior::default();
        let mut charge = Map::new();
        let mut res = vec![];
        let mut count = 0;
        for &[r, t, u] in &sites {
            let top = sg(t.count_ones());
            for (id, list) in &entries {
                let mut raw = [Row::new(), Row::new()];
                let mut vacraw = [Row::new(), Row::new()];
                let mut parents = 0;
                let mut mask0 = 0;
                for (&(rail, m, w, d), &x) in list {
                    let tp = t ^ fold(m);
                    let g = *charge.entry((m, tp)).or_insert_with(|| rr.charge(m, tp));
                    if g == 0 {
                        continue;
                    }
                    parents += 1;
                    let f0 = f(f(x * g) * sg(tp.count_ones()));
                    let atom = [r, tp, u, w];
                    for (k, v) in tab.derivative(d, atom) {
                        let c = f0 * v;
                        add(&mut raw[rail], k, c);
                        if m == 0 {
                            add(&mut vacraw[rail], k, c);
                        }
                    }
                    if m == 0 {
                        assert_eq!(tp, t);
                        assert_eq!(g, 1);
                        assert_eq!(f0, f(x * top));
                        mask0 += 1;
                    }
                }
                let dress = |xx: &[Row; 2]| -> [Row; 2] {
                    std::array::from_fn(|rail| {
                        let mut v = Row::new();
                        let eps = 2 * rail as i64 - 1;
                        for (&k, &x) in &xx[rail] {
                            let (j, z) = tab.center(k);
                            add(&mut v, k, HALF * x);
                            add(&mut v, j, f(HALF * x) * f(eps * C * z));
                        }
                        v
                    })
                };
                let signed = dress(&raw);
                let vacsigned = dress(&vacraw);
                let mut vboth = Row::new();
                for x in &vacsigned {
                    for (&k, &y) in x {
                        add(&mut vboth, k, y);
                    }
                }
                if let Some(ref dv) = direct {
                    let [vac_straight, vac_center] = dv[id];
                    let k = [r, t, u, 128];
                    let (j, phase) = tab.center(k);
                    let mut ans = Row::new();
                    add(&mut ans, k, top * vac_straight);
                    add(&mut ans, j, f(top * C * phase) * vac_center);
                    assert_eq!(vboth, ans, "mask0 A/B independent direct factors");
                } else {
                    assert!(mask0 > 0);
                    let mut demo = Row::new();
                    for key in vacraw[0]
                        .keys()
                        .chain(vacraw[1].keys())
                        .copied()
                        .collect::<BTreeSet<_>>()
                    {
                        let a = vacraw[0].get(&key).copied().unwrap_or(0);
                        let b = vacraw[1].get(&key).copied().unwrap_or(0);
                        let (j, phase) = tab.center(key);
                        add(&mut demo, key, HALF * (b + a));
                        add(&mut demo, j, f(C * phase) * f(HALF * (b - a)));
                    }
                    assert_eq!(vboth, demo);
                }
                let names = ["minus", "plus"].map(|rail| format!("{r}-{t}-{u}-{id}-{rail}.bin"));
                let bytes = signed.each_ref().map(canon);
                for (n, b) in names.iter().zip(&bytes) {
                    fs::write(dir.join(n), b).unwrap();
                }
                count += signed.iter().map(|z| z.len()).sum::<usize>();
                res.push(json!({"r_t_u":[r,t,u],"full_dual":65535,"map_id":id,"mask0_terms":mask0,"mask0_combined_hash":hash(&canon(&vboth)),"parents":parents,"minus_plus_lengths":signed.each_ref().map(|x|x.len()),"minus_plus_hash":bytes.each_ref().map(|x|hash(x)),"minus_plus_export":names}));
            }
        }
        let manifest = json!({"schema":"p05-mixed-residual-full-mask-source-v1","prime":P,"c":C,"template_sha":hash(&br),"center_sha":hash(&cr),"tables_sha":hash(&tab_raw),"positions_sha":hash(&sr),"historical_positions_sha":hash(&old),"degrees":degree,"template_terms":n,"cache_words":charge.len(),"compared_mask0_direct_ab":direct.is_some(),"direct_kernel_sha":a.get(10).map(|p|hash(&fs::read(p).unwrap())),"vacuum_controls":vac,"seed_reads":0,"total_weight_entries":count,"results":res});
        let bytes = serde_json::to_vec(&manifest).unwrap();
        fs::write(dir.join("receipt.json"), &bytes).unwrap();
        println!("{}", String::from_utf8(bytes).unwrap());
    }
}
fn main() {
    ward::go();
}
