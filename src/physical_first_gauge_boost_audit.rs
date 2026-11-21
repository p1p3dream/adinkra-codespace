//! A finite rational Lorentz boost tests the scalar leg of the unique lift.
//! No choice of spinor Lie-generator convention enters this test.
use super::*;
use num_rational::Ratio;

type Q = Ratio<i64>;
type Vec11 = [Q; V];
type Mat11 = [[Q; V]; V];

fn gauge_metric(map: &ExactPolynomialMatrix, p: Vec11, xi: Vec11) -> Mat11 {
    assert_eq!(map.columns(), V);
    let mut observed = [Q::from_integer(0); 66];
    for (c, &x) in xi.iter().enumerate() {
        for (r, input) in map.column_terms(c) {
            let power = input.monomial.exponents;
            let axis = power.iter().position(|&d| d == 1).unwrap();
            assert_eq!(power.iter().sum::<u8>(), 1);
            assert_eq!(input.imaginary_numerator, 0);
            observed[r] += p[axis] * x * Q::new(input.real_numerator, input.real_denominator);
        }
    }
    let expected: Mat11 = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let h = observed[pair(i, j, V)];
            assert_eq!(h, p[i] * xi[j] + p[j] * xi[i]);
            h
        })
    });
    expected
}

fn apply(b: &Mat11, v: Vec11) -> Vec11 {
    std::array::from_fn(|i| (0..V).map(|k| b[i][k] * v[k]).sum())
}

fn conjugate(b: &Mat11, m: &Mat11) -> Mat11 {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            (0..V)
                .flat_map(|x| (0..V).map(move |y| b[i][x] * m[x][y] * b[j][y]))
                .sum()
        })
    })
}

#[test]
fn unique_frozen_metric_gauge_lifts_do_not_intertwine_boosts() {
    let Some(path) = std::env::var_os("ADYNKRA_FK_FIRST_HOOK_LIFT_JSON") else {
        return;
    };
    let raw = fs::read(path).unwrap();
    let lifts: serde_json::Value = serde_json::from_slice(&raw).unwrap();
    let hook_receipt = std::env::var_os("ADYNKRA_FK_EXACT_HOOK_RECEIPT").unwrap();
    let hook_receipt_raw = fs::read(hook_receipt).unwrap();
    let cert: serde_json::Value = serde_json::from_slice(&hook_receipt_raw).unwrap();
    assert_eq!(cert["joint_riemann_x2_x5_kernel_dimension"], 11);
    assert_eq!(
        cert["metric_gradient_projection"],
        "identity in the emitted basis"
    );
    assert_eq!(
        cert["exact_basis_sha256"],
        format!("{:x}", Sha256::digest(&raw))
    );
    let columns = lifts["kernel_vectors_in_declared_registers"]
        .as_array()
        .unwrap();
    assert_eq!(columns.len(), V);
    let scalar: Mat11 = std::array::from_fn(|axis| {
        std::array::from_fn(|c| {
            let coeffs = columns[c].as_array().unwrap();
            let mut value = Q::from_integer(0);
            for z in coeffs {
                let k = z[0].as_u64().unwrap() as usize;
                if (H..H + WEDGE).contains(&k) {
                    panic!("unexpected scale D^2 coefficient");
                }
                let q = || {
                    Q::new(
                        z[1].as_str().unwrap().parse().unwrap(),
                        z[2].as_str().unwrap().parse().unwrap(),
                    )
                };
                if k == H + WEDGE + axis {
                    value = q();
                }
                if k >= H + MONOMIALS {
                    assert_eq!(k, H + MONOMIALS + c);
                    assert_eq!(q(), Q::from_integer(1));
                }
            }
            assert_eq!(value, Q::new(-i64::from(axis == c), 9));
            value
        })
    });
    let eta: Mat11 = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            Q::from_integer(if i != j {
                0
            } else if i == 0 {
                -1
            } else {
                1
            })
        })
    });
    let e = |i: usize| -> Vec11 { std::array::from_fn(|j| Q::from_integer(i64::from(i == j))) };
    let identity: Mat11 = std::array::from_fn(e);
    let metric = &target_sector_complex(TargetSector::Graviton).gauge;
    for i in 0..V {
        for j in 0..V {
            gauge_metric(metric, e(i), e(j));
        }
    }
    let bilinear = |p: Vec11, xi: Vec11| -> Q {
        let t = apply(&scalar, xi);
        (0..V).map(|k| p[k] * t[k]).sum()
    };
    let mut observations = Vec::new();
    for k in 1..V {
        let mut boost = identity;
        boost[0][0] = Q::new(5, 3);
        boost[k][k] = Q::new(5, 3);
        boost[0][k] = Q::new(4, 3);
        boost[k][0] = Q::new(4, 3);
        assert_eq!(conjugate(&boost, &eta), eta);
        let p = e(0);
        let xi = e(k);
        let after_p = apply(&boost, p);
        let after_xi = apply(&boost, xi);
        assert_eq!(
            gauge_metric(metric, after_p, after_xi),
            conjugate(&boost, &gauge_metric(metric, p, xi))
        );
        let old = bilinear(p, xi);
        let new = bilinear(after_p, after_xi);
        assert_eq!(old, Q::from_integer(0));
        assert_eq!(new, Q::new(-40, 81));
        observations.push(serde_json::json!({"spatial_axis":k,
            "old_scalar_numerator":*old.numer(),"new_scalar_num_den":[*new.numer(),*new.denom()]}));
    }
    eprintln!("all ten metric boost controls pass; each scalar lift changes from 0 to -40/81");
    if let Some(out) = std::env::var_os("ADYNKRA_FK_FIRST_GAUGE_BOOST_RECEIPT") {
        let report = serde_json::json!({
            "schema":"11d-frozen-first-metric-gauge-boost-obstruction-v1",
            "certified_hook_receipt_sha256":format!("{:x}",Sha256::digest(&hook_receipt_raw)),
            "source_basis_sha256":cert["exact_basis_sha256"],
            "geometry":"independent Lorentz scalar Psi, momentum and Pauli-Fierz gauge parameter both covectors",
            "metric_gradient_verified_on_all_basis_pairs":V*V,
            "lift_scale_p_xi_matrix":"-I_11/9",
            "required_lorentz_invariant_matrix":"multiple of diag(-1,1,1,1,1,1,1,1,1,1,1)",
            "proper_orthochronous_rational_boost_diagonal_and_cross":[[5,3],[4,3]],
            "boosts":observations,
            "scope":"No boost-equivariant lift of the standard metric gradients through the frozen Riemann and X2/X5 assembly at the first allowed local order with an independently transforming scale scalar. A changed spinor/scale transport, different source or nonlocal lifts are not excluded.",
        });
        fs::write(out, serde_json::to_vec_pretty(&report).unwrap()).unwrap();
    }
}

#[test]
fn dual_typed_source_section_reproduces_metric_diffeomorphisms_and_hook_canaries() {
    use crate::eleven_dimensional_h_hat_jet::canonical_dual_physical_frame_representative;
    let target = &target_sector_complex(TargetSector::Graviton).gauge;
    let gamma = crate::eleven_dimensional_majorana::real_gamma_matrices();
    let eight = [
        3u32,
        (1 << 0) | (1 << 16),
        (1 << 3) | (1 << 23),
        (1 << 7) | (1 << 31),
    ];
    let mut handled = 0;
    for v in 0..V {
        let one = CanonicalSuperPolynomial::scalar(ExactQi::one());
        let raw = LinearizedFrameSuperfields {
            h: (0..S)
                .map(|d| (d * V + v, left_multiply_d(d, &one).unwrap()))
                .collect(),
            scale: one
                .multiply_momentum(v)
                .unwrap()
                .scaled(&ExactQi::from_rational(1, 11)),
            ..LinearizedFrameSuperfields::default()
        };
        let fields = canonical_dual_physical_frame_representative(&raw).unwrap();
        assert_eq!(
            canonical_dual_physical_frame_representative(&fields).unwrap(),
            fields
        );
        assert_eq!(fields.scale, raw.scale);
        // Verify the actual formula used by the prior GPU hook probe:
        // replace each mixed gamma by -Gamma^T, including the source
        // covector eta factor on the contracted spinor trace.
        for h in 0..S {
            for a in 0..V {
                let pol = fields.h.get(&(h * V + a));
                for d in 0..S {
                    let rotated: i64 = (0..S)
                        .map(|r| i64::from(gamma[a][r][h]) * i64::from(gamma[v][d][r]))
                        .sum();
                    let delta = i64::from(a == v && h == d);
                    let expected = Q::from_integer(delta)
                        - Q::new((if v == 0 { -1 } else { 1 }) * rotated, 11);
                    let m=OrderedSuperderivativeMonomial{
                         exterior_spinor_mask:1<<d,
                         momentum:crate::eleven_dimensional_superderivative_normal_form::FormalMomentumMonomial::constant(),
                    };
                    let got = pol
                        .and_then(|p| p.terms.get(&m))
                        .cloned()
                        .unwrap_or_else(ExactQi::zero);
                    assert_eq!(
                        got,
                        ExactQi {
                            real: expected,
                            imaginary: Q::from_integer(0)
                        }
                    );
                }
            }
        }

        let frame = eq25_bosonic_frame_polynomials(&fields).unwrap();
        let actual = symmetric_metric_polynomials_from_inverse_frame(&frame);
        let g_sign = if v == 0 { 1 } else { -1 };
        let mut expected = BTreeMap::<usize, CanonicalSuperPolynomial>::new();
        for (row, c) in target.column_terms(v) {
            let axis = c.monomial.exponents.iter().position(|&d| d == 1).unwrap();
            assert_eq!(c.imaginary_numerator, 0);
            expected.entry(row).or_default().add_assign(
                &one.multiply_momentum(axis)
                    .unwrap()
                    .scaled(&ExactQi::from_rational(
                        g_sign * c.real_numerator,
                        c.real_denominator,
                    )),
            );
        }
        assert_eq!(
            actual, expected,
            "metric normalization differs on vector component {v}"
        );
        let mut canaries =
            BTreeMap::<OrderedSuperderivativeMonomial, BTreeMap<usize, ExactQi>>::new();
        visit_d_h_jet(&fields, |entry| {
            for (m, z) in &entry.polynomial.terms {
                let keep = eight.contains(&m.exterior_spinor_mask)
                    || (m.exterior_spinor_mask == 0
                        && m.momentum.exponents.iter().sum::<u16>() == 1);
                if keep {
                    assert!(
                        canaries
                            .entry(m.clone())
                            .or_default()
                            .insert(entry.coordinate, z.clone())
                            .is_none()
                    );
                }
            }
            Ok(())
        })
        .unwrap();
        for (_, h) in canaries {
            let x = physical::apply_leading_physical_x(&h);
            assert!(x.x_two_11000.is_empty() && x.x_five_10002.is_empty());
            handled += 1;
        }
    }
    assert_eq!(handled, V * 15);
    eprintln!(
        "dual-typed source: all 11 exact metric diffeomorphisms, {handled} PBW hook canaries"
    );
}
