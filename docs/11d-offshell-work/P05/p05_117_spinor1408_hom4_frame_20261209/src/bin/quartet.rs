mod frame {
    #![allow(dead_code)]
    include!("../../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    include!("../single.inc");
    fn read(p: &str) -> Value {
        serde_json::from_slice(&fs::read(p).unwrap()).unwrap()
    }
    fn q(x: &Value) -> Q {
        let t = x.as_array().unwrap();
        Q::n(
            t[0].as_str().unwrap().parse().unwrap(),
            t[1].as_str().unwrap().parse().unwrap(),
        )
    }
    fn num(x: &Value) -> usize {
        x.as_u64().unwrap() as usize
    }
    fn f(x: &Value) -> i128 {
        x.as_str().unwrap().parse().unwrap()
    }
    fn decode(x: &Value) -> QC {
        QC(Q::n(f(&x[0]), f(&x[2])), Q::n(f(&x[1]), f(&x[2])))
    }
    fn serc(x: QC) -> [String; 3] {
        let den = Q::n(x.0.1, x.1.1).1 * x.0.1;
        assert_ne!(den % P, 0);
        [
            (x.0.0 * (den / x.0.1)).to_string(),
            (x.1.0 * (den / x.1.1)).to_string(),
            den.to_string(),
        ]
    }
    fn mul(a: &Map<usize, QC>, b: &Map<usize, QC>) -> Map<usize, QC> {
        let mut z = Map::new();
        for (&i, &x) in a {
            for (&j, &y) in b {
                if i & j == 0 {
                    let mut n = 0;
                    for k in 0..16 {
                        if i >> k & 1 == 1 {
                            n += (j & ((1 << k) - 1)).count_ones();
                        }
                    }
                    pc(&mut z, i | j, x * y * QC(sign(n), O));
                }
            }
        }
        z
    }
    pub fn go() {
        let args: Vec<_> = std::env::args().collect();
        let pair =
            json!({"native_charge_conversion":native_pairs(&args[1],&[bridge(1),bridge(0)])});
        let native = read(&args[2]);
        let mut bank = Map::new();
        let mut quart = Map::new();
        for r in pair["native_charge_conversion"]["charts"][0]["images"]
            .as_array()
            .unwrap()
        {
            let a = [num(&r[0][0]), num(&r[0][1])];
            let mut z = Map::new();
            for u in r[1].as_array().unwrap() {
                pc(&mut z, num(&u[0]), QC(q(&u[1][0]), q(&u[1][1])));
            }
            assert!(bank.insert(a, z).is_none());
        }
        let (bank, single_receipt) = lifted_bank(&ops(&args[4]), &bank);
        let ev: Vec<_> = (0..32usize).filter(|s| s.count_ones() % 2 == 1).collect();
        for (i, &a) in ev.iter().enumerate() {
            for (j, &b) in ev.iter().enumerate().skip(i + 1) {
                for (k, &c) in ev.iter().enumerate().skip(j + 1) {
                    for &d in ev.iter().skip(k + 1) {
                        let z = mul(&bank[&[a, b]], &bank[&[c, d]]);
                        assert!(!z.is_empty(), "quartet {a},{b},{c},{d}");
                        assert_eq!(z, mul(&bank[&[a, d]], &bank[&[b, c]]));
                        assert_eq!(
                            z,
                            mul(&bank[&[a, c]], &bank[&[b, d]])
                                .iter()
                                .map(|(&k, &v)| (k, v * QC(-I, O)))
                                .collect()
                        );
                        quart.insert([a, b, c, d], z);
                    }
                }
            }
        }
        assert_eq!(quart.len(), 1820);
        let v: Vec<Map<usize, QC>> = native["vector_bridge"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| {
                x.as_array()
                    .unwrap()
                    .iter()
                    .map(|r| (num(&r[0]), decode(&r[1])))
                    .collect()
            })
            .collect();
        let spin: Vec<Map<usize, QC>> = native["spin_bridge"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| {
                x.as_array()
                    .unwrap()
                    .iter()
                    .map(|r| (num(&r[0]), decode(&r[1])))
                    .collect()
            })
            .collect();
        let mut maps = vec![];
        let mut moves = 0;
        let mut pins = vec![];
        for gp in 0..2 {
            for kind in [560, 144] {
                let chi = if kind == 560 { gp } else { 1 - gp };
                let path = format!("{}/4-1-{gp}-{kind}-{chi}.json", args[3]);
                let r = read(&path);
                pins.push([
                    path.split('/').next_back().unwrap().to_string(),
                    h(&fs::read(&path).unwrap()),
                ]);
                for (k, e) in r["exact_kernel"].as_array().unwrap().iter().enumerate() {
                    let mut z = Map::<(usize, usize, usize, usize), QC>::new();
                    for t in e["vstar_without_common_c"].as_array().unwrap() {
                        let key: [usize; 7] = serde_json::from_value(t[0].clone()).unwrap();
                        let [a, b, c, d, g, h, s] = key;
                        let coef = q(&t[1]);
                        let u = if kind == 560 {
                            QC(O, coef)
                        } else {
                            QC(coef, O)
                        };
                        for (&mask, &qv) in &quart[&[a, b, c, d]] {
                            for (&i, &x) in &v[g] {
                                for (&j, &y) in &v[h] {
                                    if let Some((l, m, sg)) = wedge(i, j) {
                                        for (&t, &st) in &spin[s] {
                                            moves += 1;
                                            pc(
                                                &mut z,
                                                (mask, l, m, t),
                                                u * qv * x * y * st * QC(sg, O),
                                            );
                                        }
                                    }
                                }
                            }
                        }
                    }
                    let epsilon = if gp == 0 { 1 } else { -1 };
                    let mut grp = Map::<usize, Vec<Value>>::new();
                    for ((mask, a, b, s), x) in z {
                        let [r, c, d] = serc(x);
                        grp.entry(mask).or_default().push(json!([a, b, s, r, c, d]));
                    }
                    let quartets: Vec<_> = grp
                        .into_iter()
                        .map(|(mask, e)| json!({"quartet_mask":mask,"epsilon":epsilon,"entries":e}))
                        .collect();
                    maps.push(json!({"map_id":format!("g{gp}-s{kind}-k{k}"),"input_id":"pinned-vstar","epsilon":epsilon,"quartets":quartets}));
                }
            }
        }
        assert_eq!(maps.len(), 13);
        println!(
            "{}",
            json!({"schema":"p05-1408-j4-vstar-native-geometric-v1","product_updates":moves,"single_creator":single_receipt,"literal_root_sha":h(&fs::read(&args[4]).unwrap()),"quartet_partition_checks":3640,"max_quartet_image_support":quart.values().map(|x|x.len()).max().unwrap(),"pair_sha":h(&fs::read(&args[1]).unwrap()),"geometry_sha":h(&fs::read(&args[2]).unwrap()),"checkpoint_pins":pins,"maps":maps})
        );
    }
}
fn main() {
    frame::go();
}
