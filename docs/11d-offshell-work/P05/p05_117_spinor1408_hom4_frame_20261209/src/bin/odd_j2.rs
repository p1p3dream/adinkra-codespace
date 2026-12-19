#![allow(dead_code)]
mod work {
    include!("../../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    type GS = Vec<Map<usize, QC>>;
    const ZC: QC = QC(O, O);
    const OC: QC = QC(I, O);
    fn qc(a: i128, b: i128) -> QC {
        QC(Q::n(a, b), O)
    }
    fn ci(a: i128, b: i128) -> QC {
        QC(O, Q::n(a, b))
    }
    fn invc(a: QC) -> QC {
        let n = a.0 * a.0 + a.1 * a.1;
        QC(a.0 / n, -a.1 / n)
    }
    fn addc<K: Ord + Copy>(z: &mut Map<K, QC>, a: &Map<K, QC>, f: QC) {
        for (&k, &v) in a {
            pc(z, k, v * f);
        }
    }
    fn ap(g: &GS, x: &Map<usize, QC>) -> Map<usize, QC> {
        let mut z = Map::new();
        for (&p, &v) in x {
            addc(&mut z, &g[p], v);
        }
        z
    }
    fn ph(b: &[GS], x: &Map<usize, QC>) -> GS {
        let mut z = vec![Map::new(); 32];
        for (&i, &v) in x {
            for (p, r) in z.iter_mut().enumerate() {
                addc(r, &b[i][p], v);
            }
        }
        z
    }
    fn basis() -> Vec<Map<usize, QC>> {
        let mut e = vec![];
        for i in 0..4 {
            e.push(Map::from([(i + 2, OC)]));
        }
        e.push(Map::from([(0, OC), (1, ci(-1, 2)), (6, ci(-1, 1))]));
        for i in 0..4 {
            e.push(Map::from([(i + 7, OC)]));
        }
        e.push(Map::from([(0, qc(1, 2)), (1, ci(1, 4)), (6, ci(1, 2))]));
        e
    }
    const D: [usize; 11] = [0, 6, 7, 8, 9, 10, 1, 2, 3, 4, 5];
    fn inner(a: &Map<usize, QC>, b: &Map<usize, QC>) -> QC {
        a.iter().fold(ZC, |z, (&k, &v)| {
            z + v * b.get(&D[k]).copied().unwrap_or(ZC)
        })
    }
    fn load_g(path: &str) -> (String, Vec<GS>) {
        let b = fs::read(path).unwrap();
        let pin = h(&b);
        assert_eq!(
            pin,
            "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
        );
        assert_eq!(&b[..8], b"SQPGATE1");
        let g = (0..11)
            .map(|a| {
                (0..32)
                    .map(|j| {
                        let mut z = Map::new();
                        for i in 0..32 {
                            let at = 72 + 2 * (1024 * a + 32 * j + i);
                            let x = i16::from_le_bytes(b[at..at + 2].try_into().unwrap()) as i128
                                * if (1..=5).contains(&a) { 2 } else { 1 };
                            if x != 0 {
                                z.insert(i, qc(x, 1));
                            }
                        }
                        z
                    })
                    .collect()
            })
            .collect();
        (pin, g)
    }
    fn emb(g: &[GS], v: &[Map<usize, QC>]) -> (i128, Vec<Map<usize, QC>>, usize) {
        let p = ph(g, &Map::from([(1, OC), (6, qc(-2, 1))]));
        let mut x: Vec<_> = v.iter().map(|u| ph(g, u)).collect();
        let mut vc = Map::new();
        for j in 0..32 {
            let mut z = Map::from([(j, OC)]);
            for i in 0..5 {
                z = ap(&x[i], &ap(&x[i + 5], &z));
                z.values_mut().for_each(|x| *x = *x * qc(1, 2));
            }
            if !z.is_empty() {
                vc = z;
                break;
            }
        }
        assert!(!vc.is_empty());
        assert!((0..5).all(|i| ap(&x[i], &vc).is_empty()));
        let y = ap(&p, &vc);
        let eps = [1, -1]
            .into_iter()
            .find(|&e| y == vc.iter().map(|(&k, &v)| (k, v * ci(2 * e, 1))).collect())
            .expect("p eigensign");
        // A global sign on Clifford letters changes no Lie generator. Use it to make Γ(p) abstract +2c on the vacuum.
        for gamma in &mut x {
            for col in gamma {
                col.values_mut().for_each(|u| *u = *u * qc(eps, 1));
            }
        }
        let mut spin = vec![];
        for m in 0..32 {
            let mut z = vc.clone();
            for r in (0..5).rev() {
                if m >> r & 1 != 0 {
                    z = ap(&x[r + 5], &z);
                    z.values_mut().for_each(|u| *u = *u * qc(1, 2));
                }
            }
            assert!(!z.is_empty());
            spin.push(z);
        }
        let mut sigma = spin[0].clone();
        addc(&mut sigma, &spin[16], qc(2, 1));
        assert_eq!(sigma.keys().copied().collect::<Vec<_>>(), [15]);
        let factor = invc(sigma[&15]) * qc(1, 2);
        for q in &mut spin {
            q.values_mut().for_each(|x| *x = *x * factor);
        }
        let mut sigma = spin[0].clone();
        addc(&mut sigma, &spin[16], qc(2, 1));
        assert_eq!(sigma, Map::from([(15, qc(1, 2))]));
        assert!(ap(&g[6], &sigma).is_empty());
        assert_eq!(ap(&g[1], &sigma), Map::from([(31, OC)]));
        let mut n = 0;
        for m in 0..32 {
            for i in 0..10 {
                let lhs = ap(&x[i], &spin[m]);
                let rhs = gamma(i, m).map_or(Map::new(), |(k, z)| {
                    spin[k].iter().map(|(&s, &w)| (s, w * QC(z, O))).collect()
                });
                assert_eq!(lhs, rhs);
                n += 1;
            }
            let pe = if m.count_ones() % 2 == 0 { eps } else { -eps };
            assert_eq!(
                ap(&p, &spin[m]),
                spin[m]
                    .iter()
                    .map(|(&k, &v)| (k, v * ci(2 * pe, 1)))
                    .collect()
            );
        }
        // Rank of the 32-column spin intertwiner by its inverse Fock vacuum extract.
        let mut piv = Map::<usize, Map<usize, QC>>::new();
        for mut z in spin.iter().cloned() {
            loop {
                let (&k, &x) = z.first_key_value().expect("spin bridge singular");
                if let Some(a) = piv.get(&k) {
                    addc(&mut z, a, x * qc(-1, 1));
                } else {
                    let w = invc(x);
                    z.values_mut().for_each(|v| *v = *v * w);
                    piv.insert(k, z);
                    break;
                }
            }
        }
        assert_eq!(piv.len(), 32);
        (eps, spin, n)
    }
    fn common(x: QC) -> [String; 3] {
        let d = Q::n(x.0.1, x.1.1).1 * x.0.1;
        assert_eq!(d % x.0.1, 0);
        assert_eq!(d % x.1.1, 0);
        assert_ne!(d % 65521, 0);
        [
            (x.0.0 * (d / x.0.1)).to_string(),
            (x.1.0 * (d / x.1.1)).to_string(),
            d.to_string(),
        ]
    }
    fn parse(q: &Value) -> QC {
        let b: [[String; 2]; 2] = serde_json::from_value(q.clone()).unwrap();
        QC(
            Q::n(b[0][0].parse().unwrap(), b[0][1].parse().unwrap()),
            Q::n(b[1][0].parse().unwrap(), b[1][1].parse().unwrap()),
        )
    }
    fn nn(v: &Value) -> usize {
        v.as_u64().unwrap() as usize
    }
    fn check_tensor(z: &Map<(usize, usize, usize), QC>, g: &[GS], eps: i128) {
        let p = ph(g, &Map::from([(1, OC), (6, qc(-2, 1))]));
        let pd = |v| match v {
            1 => qc(-2, 1),
            6 => OC,
            _ => ZC,
        };
        let mut t = Map::new();
        let mut ip = Map::new();
        let mut ch = Map::new();
        for (&(a, b, s), &x) in z {
            for (&k, &v) in &g[a][s] {
                pc(&mut t, (b, k), x * v);
            }
            for (&k, &v) in &g[b][s] {
                pc(&mut t, (a, k), x * v * qc(-1, 1));
            }
            pc(&mut ip, (b, s), x * pd(a));
            pc(&mut ip, (a, s), x * pd(b) * qc(-1, 1));
            for (&k, &v) in &p[s] {
                pc(&mut ch, (a, b, k), x * v);
            }
        }
        assert!(t.is_empty());
        assert!(ip.is_empty());
        assert_eq!(
            &ch,
            &z.iter().map(|(&k, &v)| (k, v * ci(2 * eps, 1))).collect()
        );
    }
    pub fn go() {
        let a: Vec<_> = std::env::args().collect();
        let f = fs::read(&a[1]).unwrap();
        let frame_sha = h(&f);
        assert_eq!(
            frame_sha,
            "4abca63f08af8fd36ef2160acd0e7a0e696ddfadcd568bf5525a8a3ecc9f70c9"
        );
        let j: Value = serde_json::from_slice(&f).unwrap();
        let (gamma_sha, g) = load_g(&a[2]);
        let v = basis();
        let p = Map::from([(1, OC), (6, qc(-2, 1))]);
        for (i, a) in v.iter().enumerate() {
            assert_eq!(inner(a, &p), ZC);
            for (j, b) in v.iter().enumerate() {
                assert_eq!(inner(a, b), if dual(i) == j { OC } else { ZC });
            }
        }
        let (e0, spin, n) = emb(&g, &v);
        let cert = fs::read(&a[3]).unwrap();
        let cert_sha = h(&cert);
        assert_eq!(
            cert_sha,
            "2a1929cb157ecc68f9ad600aa81d1c7efbb2a7b4de2a487a04187bcced20d49e"
        );
        let cert: Value = serde_json::from_slice(&cert).unwrap();
        let single = cert["single_creator"]["one_creator_columns"]
            .as_array()
            .unwrap();
        let cv = |r: &Value, n| r[n].as_str().unwrap().parse::<i128>().unwrap();
        let chart: Map<usize, (usize, QC)> = single
            .iter()
            .map(|r| {
                assert_eq!(r[1].as_array().unwrap().len(), 1);
                let c = &r[1][0][1];
                (
                    nn(&r[0]),
                    (
                        nn(&r[1][0][0]),
                        QC(Q::n(cv(c, 0), cv(c, 2)), Q::n(cv(c, 1), cv(c, 2))),
                    ),
                )
            })
            .collect();
        let mut pair = Map::new();
        for (&a, &(i, x)) in &chart {
            for (&b, &(j, y)) in chart.range((a + 1)..) {
                let g = if i < j { -I } else { I };
                pair.insert(
                    [a, b],
                    Map::from([((1usize << i) | (1usize << j), QC(g, O) * x * y)]),
                );
            }
        }
        assert_eq!(pair.len(), 120);
        let mut maps = vec![];
        let mut checks = 0;
        for case in j["proof_cases"].as_array().unwrap() {
            if nn(&case["charge_chirality"]) != 1 {
                continue;
            }
            let geom = nn(&case["geometric_chirality"]);
            let kind = nn(&case["source_kind"]);
            let sch = nn(&case["source_chirality"]);
            let eps = if geom == 0 { e0 } else { -e0 };
            let source_scale = if kind == 560 { ci(1, 1) } else { OC };
            for (k, r) in case["frame"].as_array().unwrap().iter().enumerate() {
                let mut bank = Map::<usize, Map<(usize, usize, usize), QC>>::new();
                for x in r["vstar_frame_without_common_c"].as_array().unwrap() {
                    let [j, k, a, b, s]: Site = serde_json::from_value(x[0].clone()).unwrap();
                    let rr: [String; 2] = serde_json::from_value(x[1].clone()).unwrap();
                    let z = qc(rr[0].parse().unwrap(), rr[1].parse().unwrap()) * source_scale;
                    for (&mask, &co) in &pair[&[j, k]] {
                        let dst = bank.entry(mask).or_default();
                        for (&i, &ai) in &v[a] {
                            for (&l, &bl) in &v[b] {
                                if let Some((i, l, sg)) = wedge(i, l) {
                                    for (&z0, &s0) in &spin[s] {
                                        pc(dst, (i, l, z0), z * co * ai * bl * s0 * QC(sg, O));
                                    }
                                }
                            }
                        }
                    }
                }
                bank.retain(|_, v| !v.is_empty());
                let mut pairs = vec![];
                for (m, z) in bank {
                    assert_eq!(m.count_ones(), 2);
                    check_tensor(&z, &g, eps);
                    checks += 1;
                    let e: Vec<_> = z
                        .into_iter()
                        .map(|((a, b, s), x)| {
                            let [r, c, d] = common(x);
                            json!([a, b, s, r, c, d])
                        })
                        .collect();
                    pairs.push(json!({"pair_mask":m,"epsilon":eps,"entries":e}));
                }
                assert!(!pairs.is_empty());
                maps.push(json!({"map_id":format!("g{geom}-s{kind}-k{k}"),"input_id":"pinned-vstar","source_kind":kind,"source_chirality":sch,
            "geometric_chirality":geom,"epsilon":eps,"center_eigenvalue_c_multiple":-eps,"center_projector_cZ_coefficient":eps, "pairs":pairs}));
            }
        }
        assert_eq!(maps.len(), 8);
        let z = json!({"schema":"p05-1408-vstar-native-eight-geometric-v1","frame_sha":frame_sha,"gamma_sha":gamma_sha,"creator_intertwiner_sha":cert_sha,"abstract_charge_sheet":1,
         "charge_chart":"positive c native creator chart, ordered increasing","c_mod65521":41224,
         "coordinate_convention":"normalized SQPGATE1 ambient vector slots 0..10, spin label 0..31, sorted a<b","coefficient_format":"[a,b,spin,real_num,c_num,den] with exact integers as strings","probe":{"id":"pinned-vstar","terms":[[2,6,15,"-1","0","2"]],"detected":[2,31,1],"source_common_c_already_applied":true},
         "native_spin_vacuum_p_sign":e0,"Clifford_bridge_checks":n,"geometry_trace_p_chirality_checks":checks,
         "abstract_split_vector_order":"X1..X5,Y1..Y5","vector_bridge":v.iter().map(|m|m.iter().map(|(k,v)|json!([k,common(*v)])).collect::<Vec<_>>()).collect::<Vec<_>>(),
         "spin_bridge":spin.iter().map(|m|m.iter().map(|(k,v)|json!([k,common(*v)])).collect::<Vec<_>>()).collect::<Vec<_>>(),
         "maps":maps,"scope":"signed geometric coefficient export; no compact vacuum transport or seed"});
        println!("{}", serde_json::to_string(&z).unwrap());
    }
}
fn main() {
    work::go();
}
