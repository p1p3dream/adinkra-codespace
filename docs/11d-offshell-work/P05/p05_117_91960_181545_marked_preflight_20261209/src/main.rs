mod model {
    #![allow(dead_code)]
    include!("../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    type K = [usize; 7];
    const U: QC = QC(I, O);
    const Z: QC = QC(O, O);
    fn r(a: i128, b: i128) -> QC {
        QC(Q::n(a, b), O)
    }
    fn cv(a: i128, b: i128) -> QC {
        QC(O, Q::n(a, b))
    }
    fn lis(x: QC) -> [String; 3] {
        let d = x.0.1 * x.1.1;
        assert_ne!(d % P, 0);
        [
            (x.0.0 * (d / x.0.1)).to_string(),
            (x.1.0 * (d / x.1.1)).to_string(),
            d.to_string(),
        ]
    }
    fn frac(v: &Value) -> QC {
        let z: Vec<i128> = v
            .as_array()
            .unwrap()
            .iter()
            .map(|s| s.as_str().unwrap().parse().unwrap())
            .collect();
        assert_eq!(z.len(), 3);
        QC(Q::n(z[0], z[2]), Q::n(z[1], z[2]))
    }
    fn bridge_doc(path: &str) -> (Vec<Map<usize, QC>>, Vec<Map<usize, QC>>) {
        let b = fs::read(path).unwrap();
        assert_eq!(
            h(&b),
            "6f96e2a158e7cdfefe27b87eaf4e34053cc92809befadadab2cc938558bb8b78"
        );
        let j: Value = serde_json::from_slice(&b).unwrap();
        assert_eq!(j["native_spin_vacuum_p_sign"], 1);
        let rd = |key: &str| {
            j[key]
                .as_array()
                .unwrap()
                .iter()
                .map(|r| {
                    r.as_array()
                        .unwrap()
                        .iter()
                        .map(|p| (p[0].as_u64().unwrap() as usize, frac(&p[1])))
                        .collect::<Map<_, _>>()
                })
                .collect::<Vec<_>>()
        };
        let mut v = rd("vector_bridge");
        assert_eq!(v.len(), 10);
        v.push(Map::from([(1, U), (6, r(-2, 1))]));
        (v, rd("spin_bridge"))
    }
    type T<const N: usize> = Map<[usize; N], QC>;
    fn insert<const N: usize>(
        out: &mut T<N>,
        mut k: [usize; N],
        mut x: QC,
        blocks: &[(usize, usize)],
    ) {
        for &(a, b) in blocks {
            for i in a..b {
                for j in i + 1..b {
                    if k[i] == k[j] {
                        return;
                    }
                    if k[i] > k[j] {
                        x = x * r(-1, 1);
                    }
                }
            }
            k[a..b].sort_unstable();
        }
        pc(out, k, x);
    }
    fn expand<const N: usize>(f: &[&Map<usize, QC>], blocks: &[(usize, usize)]) -> T<N> {
        assert_eq!(f.len(), N);
        let mut rows = T::<N>::from([([0; N], U)]);
        for (i, m) in f.iter().enumerate() {
            let mut next = T::<N>::new();
            for (k, x) in rows {
                for (&j, &y) in m.iter() {
                    let mut q = k;
                    q[i] = j;
                    pc(&mut next, q, x * y);
                }
            }
            rows = next;
        }
        let mut out = T::<N>::new();
        for (k, x) in rows {
            insert(&mut out, k, x, blocks);
        }
        out
    }
    fn transport<const N: usize>(
        src: &T<N>,
        vec: &[Map<usize, QC>],
        blocks: &[(usize, usize)],
    ) -> T<N> {
        let mut out = T::<N>::new();
        for (k, &x) in src {
            for (t, y) in expand(&k.map(|j| &vec[j]), blocks) {
                pc(&mut out, t, x * y);
            }
        }
        out
    }
    fn mark_ser<const N: usize>(t: &T<N>) -> Value {
        json!(
            t.iter()
                .map(|(k, &x)| json!([k.as_slice(), lis(x)]))
                .collect::<Vec<_>>()
        )
    }
    fn dot(x: &Map<usize, QC>, y: &Map<usize, QC>) -> QC {
        x.iter()
            .map(|(k, &x)| x * y.get(k).copied().unwrap_or(Z))
            .fold(Z, |a, b| a + b)
    }
    fn row(re: &Value, im: &Value, den: i128) -> Map<usize, QC> {
        let mut t = Map::new();
        for (a, c) in [(re, false), (im, true)] {
            for v in a.as_array().unwrap() {
                let k = v[0].as_u64().unwrap() as usize;
                let n = i128::from(v[1].as_i64().unwrap());
                pc(&mut t, k, if c { cv(n, den) } else { r(n, den) });
            }
        }
        t
    }
    fn dim(w: [i128; 5]) -> i128 {
        let rho = [9i128, 7, 5, 3, 1];
        let (mut n, mut d) = (1i128, 1i128);
        for i in 0..5 {
            n *= w[i] + rho[i];
            d *= rho[i];
            for j in i + 1..5 {
                n *= (w[i] + rho[i]).pow(2) - (w[j] + rho[j]).pow(2);
                d *= rho[i].pow(2) - rho[j].pow(2);
            }
        }
        assert_eq!(n % d, 0);
        n / d
    }
    pub fn go() {
        let a: Vec<_> = std::env::args().collect();
        assert_eq!(a.len(), 4);
        let (vec, _) = bridge_doc(&a[1]);
        let e = Map::from([(4, cv(1, 4)), (9, cv(-1, 2)), (10, r(-1, 4))]);
        let x = Map::from([(0, U)]);
        let y = Map::from([(1, U)]);
        let z = Map::from([(2, U)]);
        let b44 = [(3, 5), (5, 7)];
        let b84 = [(4, 8)];
        let s44 = expand::<7>(&[&e, &e, &e, &e, &x, &e, &x], &b44);
        let s84 = expand::<8>(&[&e, &e, &e, &e, &e, &x, &y, &z], &b84);
        let m44 = transport(&s44, &vec, &b44);
        let m84 = transport(&s84, &vec, &b84);
        assert_eq!(m44, T::from([([6, 6, 6, 2, 6, 2, 6], U)]));
        assert_eq!(m84, T::from([([6, 6, 6, 6, 2, 3, 4, 6], r(-1, 1))]));
        let detector44 = m44.values().copied().next().unwrap() * r(-1, 1) * r(-1, 1);
        let detector84 = m84.values().copied().next().unwrap() * r(-1, 1);
        assert_eq!((detector44, detector84), (U, U));
        let load = |path: &str, pin: &str| -> Value {
            let b = fs::read(path).unwrap();
            assert_eq!(h(&b), pin);
            serde_json::from_slice(&b).unwrap()
        };
        let p44 = "a0b8b05620b25b726c8ff0d8fd329461d7b5fbe1b20c5e810c01c3220169ab7d";
        let p84 = "7f0f93e0bc5d8f41c90c39b41b4710c0bceb57f4cd1fec91c57194c4e3442988";
        let q = load(&a[2], p44);
        let x = &q["ordinary_equation_first_normal"];
        let y = &q["ordinary_equation_detector"];
        let u = row(&x["numerator_re"], &x["numerator_im"], 4);
        let v = row(&y["re"], &y["im"], 1);
        assert_eq!(dot(&u, &v), U);
        let q = load(&a[3], p84);
        let u = row(&q["field_numerators"][0], &q["field_numerators"][1], 4);
        let v = row(
            &q["detector_numerators"][0],
            &q["detector_numerators"][1],
            2,
        );
        assert_eq!(dot(&u, &v), U);
        assert_eq!(dim([10, 4, 0, 0, 0]), 91960);
        assert_eq!(dim([10, 2, 2, 2, 0]), 181545);
        let grid = (-5i32..=5)
            .map(|mu| {
                let get = |s: i32| {
                    (0..=20)
                        .filter_map(|d| {
                            let e = d + mu + s;
                            (e < 0 && e.rem_euclid(2) == 0).then_some([d, e])
                        })
                        .collect::<Vec<_>>()
                };
                json!({"mu":mu,"positive":get(0),"negative_with_t":get(1)})
            })
            .collect::<Vec<_>>();
        assert_eq!(grid[0]["positive"], json!([[1, -4], [3, -2]]));
        assert_eq!(grid[0]["negative_with_t"], json!([[0, -4], [2, -2]]));
        println!(
            "{}",
            json!({"schema":"p05-91960-181545-lowest-mark-ordinary-source-v1","cases":[{"dimension":91960,"doubled_B5":[10,4,0,0,0],"ell_slots":3,"normalized_native":mark_ser(&m44),"normalized_split":mark_ser(&s44),"fixed_null_detector":"unit x^2","ordinary_sha":p44},{"dimension":181545,"doubled_B5":[10,2,2,2,0],"ell_slots":4,"normalized_native":mark_ser(&m84),"normalized_split":mark_ser(&s84),"fixed_null_detector":"unit x1^x2^x3","ordinary_sha":p84}],"ordinary_pair":[1,1],"boost":-5,"reference_prefactor_power":0,"mark_A":-1,"positive_count_1_3_5_powers":[-4,-2,0],"positive_odd_raw_factor":1,"constant_pole_grid":grid,"physical_reads":0})
        );
    }
}
fn main() {
    model::go();
}
