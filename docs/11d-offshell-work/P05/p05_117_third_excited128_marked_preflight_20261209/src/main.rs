mod model {
    #![allow(dead_code)]
    include!("../../p05_117_spinor1408_hom_frame_20261209/src/main.rs");
    type K = [usize; 6];
    type T = Map<K, QC>;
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
    fn ambient(t: &T, vec: &[Map<usize, QC>], spin: &[Map<usize, QC>]) -> T {
        let mut z = T::new();
        for (&[a, b, c, d, e, f], &x) in t {
            for (&i, &p) in &vec[a] {
                for (&j, &q) in &vec[b] {
                    for (&k, &v) in &vec[c] {
                        for (&l, &u) in &vec[d] {
                            for (&m, &y) in &vec[e] {
                                if let Some((l, m, s)) = wedge(l, m) {
                                    for (&n, &w) in &spin[f] {
                                        pc(
                                            &mut z,
                                            [i, j, k, l, m, n],
                                            x * p * q * v * u * y * w * QC(s, O),
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        z
    }
    fn ser_t(t: &T) -> Value {
        json!(
            t.iter()
                .map(|(k, &v)| json!([k, lis(v)]))
                .collect::<Vec<_>>()
        )
    }
    type Gam = Vec<Vec<Vec<(usize, i32)>>>;
    fn load_raw(path: &str) -> Gam {
        let b = fs::read(path).unwrap();
        assert_eq!(
            h(&b),
            "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
        );
        (0..11)
            .map(|v| {
                (0..32)
                    .map(|s| {
                        (0..32)
                            .filter_map(|i| {
                                let p = 72 + 2 * (1024 * v + 32 * s + i);
                                let x = i32::from(i16::from_le_bytes([b[p], b[p + 1]]))
                                    * if (1..=5).contains(&v) { 2 } else { 1 };
                                (x != 0).then_some((i, x))
                            })
                            .collect()
                    })
                    .collect()
            })
            .collect()
    }
    pub fn go() {
        let a: Vec<_> = std::env::args().collect();
        assert_eq!(a.len(), 4, "BRIDGE GAMMA ORDINARY_RECEIPT");
        let (vec, spin) = bridge_doc(&a[1]);
        let raw = load_raw(&a[2]);
        let ell = Map::from([(4, cv(1, 4)), (9, cv(-1, 2)), (10, r(-1, 4))]);
        let mut v = T::new();
        for (&i, &a) in &ell {
            for (&j, &b) in &ell {
                for (&k, &c) in &ell {
                    for (&h, &d) in &ell {
                        let (m, n, s) = wedge(h, 0).unwrap();
                        for (mu, x) in [(0, 1), (16, 2)] {
                            pc(
                                &mut v,
                                [i, j, k, m, n, mu],
                                a * b * c * d * r(x, 1) * QC(s, O),
                            );
                        }
                    }
                }
            }
        }
        let t = ambient(&v, &vec, &spin);
        assert_eq!(t, T::from([([6, 6, 6, 2, 6, 15], r(-1, 2))]));
        assert!(raw[2][15].is_empty());
        assert!(raw[6][15].is_empty());
        assert_eq!(raw[1][15], vec![(31, 2)]);
        // The decoded Clifford action is Gamma(k) on this slot.
        // Each internal marked vector 6 denotes ell and the bivector is ordered x^ell.
        let detector = r(-1, 2) * r(-1, 1) * r(raw[1][15][0].1 as i128, 1);
        assert_eq!(detector, U);
        let bb = fs::read(&a[3]).unwrap();
        let ordinary_sha = h(&bb);
        assert_eq!(
            ordinary_sha,
            "f6a8191cb1dd9d9a0f28697eb651c94cfdc5dc8d82bbb2136ef4976bcec13cae"
        );
        let q: Value = serde_json::from_slice(&bb).unwrap();
        let q = &q["ordinary"];
        let co = |name: &str, den: i128| -> Map<usize, QC> {
            q[name]
                .as_array()
                .unwrap()
                .iter()
                .map(|a| {
                    (
                        a[0].as_u64().unwrap() as usize,
                        QC(
                            Q::n(a[1].as_i64().unwrap() as i128, den),
                            Q::n(a[2].as_i64().unwrap() as i128, den),
                        ),
                    )
                })
                .collect()
        };
        let z = co("matched_equation", 1);
        let rho = co(
            "equation_detector_numerator",
            q["equation_detector_denominator"].as_i64().unwrap() as i128,
        );
        let mut pair = Z;
        for (k, x) in z {
            pair = pair + rho[&k] * x;
        }
        assert_eq!(pair, U);
        let w = [9i128, 3, 1, 1, 1];
        let rr = [9i128, 7, 5, 3, 1];
        let (mut n, mut d) = (1i128, 1i128);
        for i in 0..5 {
            n *= w[i] + rr[i];
            d *= rr[i];
            for j in i + 1..5 {
                n *= (w[i] + rr[i]).pow(2) - (w[j] + rr[j]).pow(2);
                d *= rr[i].pow(2) - rr[j].pow(2);
            }
        }
        assert_eq!(n, 157696 * d);
        let mut grid = vec![];
        for mu2 in (-9i32..=9).step_by(2) {
            let a = (mu2 - 1) / 2;
            let sign = if a.rem_euclid(2) == 0 { 1 } else { -1 };
            let rows = |sg: i32, shift: i32| {
                (0..=20i32)
                    .filter_map(move |d| {
                        let raw = if d % 2 == 0 { 1 } else { -1 };
                        let p = d + a + shift;
                        (sg * raw * sign == 1 && p < 0).then_some([d, p])
                    })
                    .collect::<Vec<_>>()
            };
            grid.push(json!({"doubled_mu":mu2,"A":sign,"positive_constant_poles":rows(1,0),"negative_after_sheet_factor_constant_poles":rows(-1,1)}));
        }
        assert_eq!(
            grid[0]["positive_constant_poles"],
            json!([[1, -4], [3, -2]])
        );
        assert_eq!(
            grid[0]["negative_after_sheet_factor_constant_poles"],
            json!([[0, -4], [2, -2]])
        );
        let mut phase = U;
        for _ in 0..8 {
            phase = phase * cv(-1, 1);
        }
        assert_eq!(phase, U);
        println!(
            "{}",
            json!({"schema":"p05-157696-lowest-mark-source-v1","doubled_highest_weight":w.map(|x|x as i64),"dimension":157696,"signed_native":ser_t(&t),"signed_split":ser_t(&v),"coordinate_order":["X1","X2","X3","X4","X5","Y1","Y2","Y3","Y4","Y5","p"],"tensor_order":["vector1","vector2","vector3","bivector_a","bivector_b","spinor"],"ordinary_receipt_sha":ordinary_sha,"ordinary_pair":lis(pair),"fixed_null_detector":"unit w2 lambda31","boost_doubled":-9,"prefactor_doubled":-1,"A_at_mark":-1,"compensating_scalar":"-c","positive_d1_d3_d5":[-4,-2,0],"middle_creator_center_phase":lis(phase),"grid":grid,"physical_reads":0})
        );
    }
}
fn main() {
    model::go();
}
