//! First-derivative candidate extension for the undressed A3 gauge arrow.
//! This is a different source, not a replacement of the frozen checklist.
use super::*;
use crate::eleven_dimensional_superderivative_normal_form::{
    CanonicalSuperPolynomial, OrderedSuperderivativeMonomial, left_multiply_d,
};
use crate::eleven_dimensional_target_equation_complex::{TargetSector, target_sector_complex};
type Formal = BTreeMap<(usize, OrderedSuperderivativeMonomial), ExactQi>;

fn add_poly(form: &mut Formal, row: usize, incoming: &CanonicalSuperPolynomial, with: &ExactQi) {
    for (m, z) in &incoming.terms {
        let key = (row, m.clone());
        let value = form.entry(key.clone()).or_insert_with(ExactQi::zero);
        value.add_assign(&with.multiply(z));
        if value.is_zero() {
            form.remove(&key);
        }
    }
}

fn composition(parameter_pair: usize, band_selection: Option<usize>) -> Formal {
    let unit = CanonicalSuperPolynomial::scalar(ExactQi::one());
    let mut answer = Formal::new();
    let derivatives = (0..S)
        .map(|a| left_multiply_d(a, &unit).unwrap())
        .collect::<Vec<_>>();
    let products = (0..S)
        .map(|d| {
            (0..S)
                .map(|e| left_multiply_d(d, &derivatives[e]).unwrap())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    for e in 0..S {
        let dual = SpinForm::from([(parameter_pair * S + e, ExactQi::one())]);
        let fundamental = charge_transport(&dual, -1);
        let v = band_selection
            .map(|j| band(&fundamental, 2, j))
            .unwrap_or(fundamental);
        for (i, coefficient) in v {
            let mask = form_layout(2).index_to_mask[i / S];
            let spinor = i % S;
            for a in 0..V {
                let bit = 1_u16 << a;
                if mask & bit != 0 {
                    continue;
                }
                let sgn = if (mask & (bit - 1)).count_ones() % 2 == 0 {
                    1
                } else {
                    -1
                };
                let (d, g) = gamma_columns()[a][spinor];
                let row = form_layout(3).mask_to_index[(mask | bit) as usize].unwrap();
                // A = -(i/16) D^t Gamma_a Upsilon_{bc} antisymmetrized
                // as an ordinary differential form. The spinor in Upsilon
                // is fundamental; the derivative is dual.
                let multiplier = coefficient
                    .times_i()
                    .scaled(&rr(-sgn * g * lorentz_sign(a), 16));
                add_poly(&mut answer, row, &products[d][e], &multiplier);
            }
        }
    }
    answer
}

fn plus(left: &mut Formal, right: &Formal) {
    for (key, new) in right {
        let out = left.entry(key.clone()).or_insert_with(ExactQi::zero);
        out.add_assign(new);
        if out.is_zero() {
            left.remove(key);
        }
    }
}

fn literal_target_column(col: usize) -> Formal {
    use crate::eleven_dimensional_superderivative_normal_form::FormalMomentumMonomial;
    let mut out = Formal::new();
    for (row, term) in target_sector_complex(TargetSector::FourForm)
        .gauge
        .column_terms(col)
    {
        let powers: [u16; V] = term.monomial.exponents.map(u16::from);
        let m = OrderedSuperderivativeMonomial {
            exterior_spinor_mask: 0,
            momentum: FormalMomentumMonomial { exponents: powers },
        };
        let z = ExactQi {
            real: rr(term.real_numerator, term.real_denominator),
            imaginary: rr(term.imaginary_numerator, term.imaginary_denominator),
        };
        assert!(out.insert((row, m), z).is_none());
    }
    out
}

#[test]
fn spinor_twoform_source_lifts_every_undressed_a3_gauge_column() {
    // Full local derivative-spinor two-form source decomposes in degree
    // two as primitive 1408, Clifford-wedge 320, Clifford-square 32.
    let sector = target_sector_complex(TargetSector::FourForm);
    for b in 0..55 {
        assert_eq!(composition(b, None), literal_target_column(b));
    }
    assert!(sector.curvature.multiply(&sector.gauge).is_zero());
    let probe = lexicographic_combinations(2)
        .iter()
        .position(|x| x == &[1, 2])
        .unwrap();
    let projected = [
        composition(probe, Some(0)),
        composition(probe, Some(1)),
        composition(probe, Some(2)),
    ];
    let mut check = Formal::new();
    for x in &projected {
        plus(&mut check, x);
    }
    assert_eq!(check, literal_target_column(probe));
    let keys = projected
        .iter()
        .flat_map(|s| s.keys())
        .filter(|(_, m)| m.exterior_spinor_mask != 0)
        .collect::<BTreeSet<_>>();
    let mut entries = Vec::<(usize, u32, [Ratio<i64>; 3])>::new();
    for key in keys {
        let values = std::array::from_fn(|j| {
            projected[j]
                .get(key)
                .map(|z| {
                    assert_eq!(*z.real.numer(), 0);
                    z.imaginary
                })
                .unwrap_or_else(|| r(0))
        });
        assert_eq!(values.iter().copied().sum::<Ratio<i64>>(), r(0));
        entries.push((key.0, key.1.exterior_spinor_mask, values));
    }
    let first = entries.first().unwrap();
    assert!(first.2.iter().any(|x| *x.numer() != 0));
    let det = |a: &[Ratio<i64>; 3], b: &[Ratio<i64>; 3]| a[0] * b[1] - a[1] * b[0];
    let another = entries.iter().find(|x| *det(&first.2, &x.2).numer() != 0);
    let rank = if another.is_some() { 2 } else { 1 };
    let expected = literal_target_column(probe);
    let (witness_register, unit) = expected.first_key_value().unwrap();
    assert_eq!(unit, &ExactQi::one());
    let normalizations = projected
        .iter()
        .map(|m| {
            m.get(witness_register)
                .cloned()
                .unwrap_or_else(ExactQi::zero)
                .real
        })
        .collect::<Vec<_>>();
    let mut all = Vec::new();
    let slice = |weights: [Ratio<i64>; 3]| {
        let mut out = Formal::new();
        for (weight, terms) in weights.into_iter().zip(&projected) {
            let scaled = terms
                .iter()
                .filter_map(|(k, v)| {
                    let z = v.scaled(&weight);
                    (!z.is_zero()).then(|| (k.clone(), z))
                })
                .collect::<Formal>();
            plus(&mut out, &scaled);
        }
        out
    };
    for j in 0..3 {
        if *normalizations[j].numer() != 0 {
            let mut weights = [r(0); 3];
            weights[j] = r(1) / normalizations[j];
            if slice(weights) == expected {
                all.push(weights);
            }
        }
    }
    for a in 0..3 {
        for b in a + 1..3 {
            if *first.2[a].numer() == 0 || *first.2[b].numer() == 0 {
                continue;
            }
            let mut scales = [r(0); 3];
            scales[a] = first.2[b];
            scales[b] = -first.2[a];
            let n = (0..3)
                .map(|i| scales[i] * normalizations[i])
                .sum::<Ratio<i64>>();
            if *n.numer() != 0 {
                let weights = scales.map(|x| x / n);
                if slice(weights) == expected {
                    all.push(weights);
                }
            }
        }
    }
    all.push([r(1); 3]);
    let support = |v: &[Ratio<i64>; 3]| v.iter().filter(|n| *n.numer() != 0).count();
    let best = all.iter().map(support).min().unwrap();
    let minimal = all
        .into_iter()
        .filter(|z| support(z) == best)
        .collect::<Vec<_>>();
    assert_eq!(slice(minimal[0]), expected);
    let chosen = [r(0), rr(9, 2), rr(-25, 3)];
    assert!(minimal.contains(&chosen));
    for b in 0..55 {
        let mut combined = Formal::new();
        for j in 1..=2 {
            let scaled = composition(b, Some(j))
                .into_iter()
                .map(|(k, v)| (k, v.scaled(&chosen[j])))
                .collect::<Formal>();
            plus(&mut combined, &scaled);
        }
        assert_eq!(combined, literal_target_column(b));
    }
    for e in 0..S {
        let seed = charge_transport(&SpinForm::from([(probe * S + e, ExactQi::one())]), -1);
        let one = band(&seed, 2, 1);
        let two = band(&seed, 2, 2);
        let mut compressed = scale(act::<false>(&one, 2), rr(1, 2));
        axpy(&mut compressed, &act::<false>(&two, 2), rr(-5, 12));
        let mut expected = scale(one, rr(9, 2));
        axpy(&mut expected, &two, rr(-25, 3));
        assert_eq!(act::<true>(&compressed, 1), expected);
    }
    let encode = |u: &(usize, u32, [Ratio<i64>; 3])| {
        serde_json::json!({
            "potential_row":u.0,"exterior_mask":u.1,
            "imaginary_numerators_denominators":u.2.map(|x|[*x.numer(),*x.denom()])
        })
    };
    eprintln!(
        "alternate spinor-twoform: all 55 ordinary A3 gauge columns; exterior rank {rank}; minimal normalized corrections {minimal:?}; momentum coefficients {normalizations:?}"
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_ALTERNATE_THREEFORM_SOURCE_RECEIPT") {
        let data = serde_json::json!({
            "schema":"11d-alternate-spinor-twoform-undressed-A3-gauge-lift-v1",
            "source_spinor_twoform_dimensions_by_primitive":[1408,320,32],
            "all_target_gauge_columns":55,
            "smallest_tested_source_dimension":352,
            "vector_spinor_352_all_columns_verified":55,
            "vector_spinor_lift":"(1/2) T P_1 C^-1 D B - (5/12) T P_2 C^-1 D B; A reads W times this source through the displayed spinor-twoform contraction",
            "proof":"A=-(i/16)D^t Gamma wedge Upsilon; K= C^-1 D B. Full exterior operator exactly equals p wedge B. Projected cases use the multiplicity-one Clifford bands.",
            "selected_parameter_pair":[1,2],"rank_of_nongauge_exterior_response":rank,
            "witness":[Some(encode(first)),another.map(encode)],
            "full_unprojected_normalized_relative_coefficients":[1,1,1],
            "tested_minimal_projector_solutions_num_den":minimal.iter()
                .map(|z|z.map(|x|[*x.numer(),*x.denom()])).collect::<Vec<_>>(),
            "single_target_momentum_coefficient_normalizations_num_den":normalizations.iter()
                .map(|x|[*x.numer(),*x.denom()]).collect::<Vec<_>>(),
            "boundary":"An alternate source, not the frozen H plus independent scale source. Closes only the A3 gauge arrow; gauge-for-gauge on the parent and the gravitino/descendant coupling are not certified.",
        });
        fs::write(out, serde_json::to_vec_pretty(&data).unwrap()).unwrap();
    }
}

fn shifted_parent_response(pair: usize, weights: [Ratio<i64>; 3]) -> Formal {
    let mut out = Formal::new();
    for (j, weight) in weights.into_iter().enumerate() {
        if *weight.numer() == 0 {
            continue;
        }
        let x = composition(pair, Some(j))
            .into_iter()
            .map(|(key, v)| (key, v.scaled(&weight)))
            .collect::<Formal>();
        plus(&mut out, &x);
    }
    out
}

#[test]
fn derivative_threeform_gauge_participates_in_gravitino_auxiliary_descendant() {
    // From the strict source-to-A3 result, D A K_B = p wedge C^-1 D B.
    // Check which irreducible inputs in that derivative-twoform tensor
    // have an observable gravitino curl in the unique potential split.
    let mut bad = Vec::new();
    let mut null_canaries = 0;
    for j in 0..3 {
        let mut witness = None;
        for key in 0..(5 * S) {
            let source = band(&SpinForm::from([(key, ExactQi::one())]), 2, j);
            assert!(!source.is_empty());
            for axis in 0..V {
                let response = momentum_wedge(&source, 2, axis);
                let x = split_three_form_potential(&response);
                let curl = momentum_wedge(&x.gravitino_potential, 1, axis);
                if j == 2 {
                    // In the trace band source=W^2 chi, p wedge commutes
                    // with W^2. The potential split has no aux and gives
                    // precisely the pure Rarita gradient -4 p chi.
                    let chi = scale(act::<false>(&act::<false>(&source, 2), 1), rr(1, 220));
                    assert_eq!(source, act::<true>(&act::<true>(&chi, 0), 1));
                    assert!(x.primitive_three.is_empty() && x.primitive_two.is_empty());
                    assert_eq!(
                        x.gravitino_potential,
                        scale(momentum_wedge(&chi, 0, axis), r(-4))
                    );
                    assert!(curl.is_empty());
                    null_canaries += 1;
                } else if let Some((&k, z)) = curl.first_key_value() {
                    witness = Some(serde_json::json!({"degree_two_input_band":j,
                        "canonical_seed_column":key,"momentum_axis":axis,"curl_row":k,
                        "coefficient":[*z.real.numer(),*z.real.denom(),*z.imaginary.numer(),*z.imaginary.denom()]}));
                    break;
                }
            }
            if witness.is_some() {
                break;
            }
            if j == 2 && key == 2 * S + 5 {
                break;
            }
        }
        if j < 2 {
            bad.push(witness.expect("expected a nonzero Clifford-band obstruction"));
        } else {
            assert!(witness.is_none());
        }
    }

    // Replace the cheapest A-only parent P1+P2 by P0+P1. Its B lift
    // retains the 1408 and 320 and makes the algebraic subtraction
    // Z=(28/25)P0 U + (8/11)P1 U available.
    let weights = [rr(25, 28), rr(11, 8), r(0)];
    let z = [rr(28, 25), rr(8, 11), r(0)];
    let mut residual_canaries = 0;
    for pair in 0..55 {
        assert_eq!(
            shifted_parent_response(pair, weights),
            literal_target_column(pair)
        );
        for e in 0..S {
            let source = charge_transport(&SpinForm::from([(pair * S + e, ExactQi::one())]), -1);
            let p0 = band(&source, 2, 0);
            let p1 = band(&source, 2, 1);
            let p2 = band(&source, 2, 2);
            let mut sum = scale(p0, weights[0] * z[0]);
            axpy(&mut sum, &p1, weights[1] * z[1]);
            axpy(&mut sum, &p2, r(1));
            assert_eq!(sum, source);
            // The missing trace band is left over in D A - p wedge Z.
            let chi = scale(act::<false>(&act::<false>(&p2, 2), 1), rr(1, 220));
            assert_eq!(p2, act::<true>(&act::<true>(&chi, 0), 1));
            residual_canaries += 1;
        }
    }
    eprintln!(
        "U(1408+320): exact 55-column potential gauge; {} independent derivative columns leave only a pure gravitino gradient",
        residual_canaries
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_THREEFORM_GRAVITINO_COUPLING_RECEIPT") {
        let proof = serde_json::json!({
            "schema":"11d-alternate-threeform-gravitino-coupled-gauge-v1",
            "tested_ansatz":"One-derivative A(U) and potential split of C^-1 D A-p wedge Z(U), with Z algebraic and Lorentz equivariant",
            "nonzero_curl_witnesses_on_missing_bands":bad,
            "trace_band_pure_rarita_gradient_canaries":null_canaries,
            "cheap_352_missing_primitive_1408_cannot_be_repaired_by_algebraic_Z":true,
            "replacement_source_dimension":1728,"replacement_source_bands":[1408,320],
            "A_gauge_columns_verified":55,
            "coefficient_identity_checks_for_D_B":residual_canaries,
            "K_band_coefficients":[[25,28],[11,8],[0,1]],
            "Z_band_coefficients":[[28,25],[8,11],[0,1]],
            "D_A_minus_p_Z_under_B":"W^2(p wedge chi_B), chi_B=T^2 P2 C^-1 D B/220",
            "physical_gravitino_curl_under_B":0,
            "primitive_auxiliaries_under_B":0,
            "scope":"This alternate source lifts undressed A3 gauge and has a coupled gravitino/auxiliary output with zero physical curl under it. The independent undressed fermionic gauge, source Q descent, and unchanged descendant remain open.",
        });
        fs::write(out, serde_json::to_vec_pretty(&proof).unwrap()).unwrap();
    }
}

#[test]
fn algebraic_spinor_shift_cannot_preserve_a3_on_the_full_twoform_source() {
    use crate::eleven_dimensional_superderivative_normal_form::FormalMomentumMonomial;
    let seed = SpinForm::from([(0, ExactQi::one())]);
    let trace = act::<true>(&act::<true>(&seed, 0), 1);
    assert!(!trace.is_empty());
    let mut coeffs = Formal::new();
    for (&i, z) in &trace {
        let spin = i % S;
        let mask = form_layout(2).index_to_mask[i / S];
        for a in 0..V {
            let bit = 1u16 << a;
            if mask & bit != 0 {
                continue;
            }
            let (d, g) = gamma_columns()[a][spin];
            let parity = if (mask & (bit - 1)).count_ones() % 2 == 0 {
                1
            } else {
                -1
            };
            let row = form_layout(3).mask_to_index[(mask | bit) as usize].unwrap();
            let unit = CanonicalSuperPolynomial::scalar(ExactQi::one());
            let derivative = left_multiply_d(d, &unit).unwrap();
            add_poly(
                &mut coeffs,
                row,
                &derivative,
                &z.times_i().scaled(&rr(-g * parity * lorentz_sign(a), 16)),
            );
        }
    }
    assert!(!coeffs.is_empty());
    let mut words = BTreeMap::<u32, SpinForm>::new();
    for ((row, m), value) in &coeffs {
        assert_eq!(m.momentum, FormalMomentumMonomial::constant());
        words
            .entry(m.exterior_spinor_mask)
            .or_default()
            .insert(row * S, value.clone());
    }
    let mut curvature = None;
    'outer: for (m, x) in &words {
        for axis in 0..V {
            let q = momentum_wedge(x, 3, axis);
            if let Some((&i, z)) = q.first_key_value() {
                curvature = Some((*m, axis, i, z.clone()));
                break 'outer;
            }
        }
    }
    let (spinor_mask, axis, row, z) = curvature.unwrap();
    eprintln!("algebraic spinor shift in W^2(32) has nonzero p D epsilon four-form curvature");
    if let Some(out) = std::env::var_os("ADYNKRA_FK_THREEFORM_ALGEBRAIC_SPINOR_RECEIPT") {
        let proof = serde_json::json!({
            "schema":"11d-alternate-twoform-source-algebraic-spinor-gauge-obstruction-v1",
            "only_possible_algebraic_spinor_in_full_1760":"W^2(32)",
            "nonzero_D_A_coefficients_on_spinor0":coeffs.len(),
            "fourform_curvature_witness":{
                "ordered_D_mask":spinor_mask,"momentum_axis":axis,"target_fourform_row":row/S,
                "coefficient":[*z.real.numer(),*z.real.denom(),*z.imaginary.numer(),*z.imaginary.denom()]
            },
            "consequence":"An undressed p epsilon variation from a weight-two gravitino map on this parent would require an algebraic spinor lift. It either does not occur (1728) or violates the fixed A3 curvature (full 1760).",
        });
        fs::write(out, serde_json::to_vec_pretty(&proof).unwrap()).unwrap();
    }
}

fn source_potential(source: &SpinForm) -> Formal {
    let mut coeffs = Formal::new();
    let unit = CanonicalSuperPolynomial::scalar(ExactQi::one());
    let one = (0..S)
        .map(|d| left_multiply_d(d, &unit).unwrap())
        .collect::<Vec<_>>();
    for (&i, z) in source {
        let mask = form_layout(2).index_to_mask[i / S];
        let s = i % S;
        for a in 0..V {
            let bit = 1u16 << a;
            if mask & bit != 0 {
                continue;
            }
            let (d, g) = gamma_columns()[a][s];
            let parity = if (mask & (bit - 1)).count_ones() % 2 == 0 {
                1
            } else {
                -1
            };
            let f = form_layout(3).mask_to_index[(mask | bit) as usize].unwrap();
            add_poly(
                &mut coeffs,
                f,
                &one[d],
                &z.times_i().scaled(&rr(-parity * g * lorentz_sign(a), 16)),
            );
        }
    }
    coeffs
}

fn fundamental_derivative_pairs(a: &Formal) -> BTreeMap<u32, SpinForm> {
    let mut words = BTreeMap::<u32, SpinForm>::new();
    for ((i, m), z) in a {
        assert_eq!(m.exterior_spinor_mask.count_ones(), 1);
        let phi = CanonicalSuperPolynomial {
            terms: BTreeMap::from([(m.clone(), z.clone())]),
        };
        for d in 0..S {
            let outer = left_multiply_d(d, &phi).unwrap();
            for (mono, v) in outer.terms {
                if mono.exterior_spinor_mask.count_ones() == 2 {
                    add_sparse(
                        words.entry(mono.exterior_spinor_mask).or_default(),
                        i * S + d,
                        v,
                    );
                }
            }
        }
    }
    words
        .values_mut()
        .for_each(|x| *x = charge_transport(x, -1));
    words
}

#[test]
fn coupled_twoform_branch_has_nonzero_rarita_and_required_descendant_auxiliaries() {
    let mut curl_witness = None;
    let mut primitive_witness = None;
    'search: for j in [0, 1] {
        for seed in [0, 7, 35, 119] {
            let u = band(&SpinForm::from([(seed, ExactQi::one())]), 2, j);
            let a = source_potential(&u);
            assert!(!a.is_empty());
            for (mask, dp) in fundamental_derivative_pairs(&a) {
                assert!(mask.count_ones() == 2);
                let pieces = split_three_form_potential(&dp);
                for axis in 0..V {
                    let df = to_descendant(&momentum_wedge(&dp, 3, axis));
                    let curl = momentum_wedge(&pieces.gravitino_potential, 1, axis);
                    if curl_witness.is_none() {
                        if let Some((&row, z)) = curl.first_key_value() {
                            curl_witness = Some(
                                serde_json::json!({"source_band":j,"seed_column":seed,
                                 "D2_mask":mask,"momentum_axis":axis,"curl_row":row,
                                 "qi":[*z.real.numer(),*z.real.denom(),*z.imaginary.numer(),*z.imaginary.denom()]}),
                            );
                        }
                    }
                    if primitive_witness.is_none() {
                        let split = split_descendant(&df);
                        if let Some((&row, z)) = split.quotient_representative.first_key_value() {
                            primitive_witness = Some(
                                serde_json::json!({"source_band":j,"seed_column":seed,
                              "D2_mask":mask,"momentum_axis":axis,"quotient_row":row,
                              "qi":[*z.real.numer(),*z.real.denom(),*z.imaginary.numer(),*z.imaginary.denom()]}),
                            );
                        }
                    }
                    if curl_witness.is_some() && primitive_witness.is_some() {
                        break 'search;
                    }
                }
            }
        }
    }
    let curl = curl_witness.expect("source-to-gravitino coupling could have been pure gauge");
    let primitive = primitive_witness.expect("nonzero off-image descendant not found");
    eprintln!(
        "independent 1728 has a nonzero p D2 gravitino curl and a nonzero primitive descendant quotient"
    );
    if let Some(path) = std::env::var_os("ADYNKRA_FK_THREEFORM_COUPLED_OFFIMAGE_RECEIPT") {
        let data = serde_json::json!({
            "schema":"11d-1728-coupled-source-nontrivial-gravitino-offimage-v1",
            "nonzero_curl_from_potential_split":curl,
            "nonzero_unchanged_descendant_quotient":primitive,
            "subtraction_cannot_affect_selected_D2_coefficient":"p wedge Z has explicit momentum and no D, so it vanishes in the selected p D2 DF band; at the curvature-descendant level p wedge p wedge Z vanishes identically.",
            "scope":"Independent 1728 source with displayed A map. Its coupled gravitino is not identically gauge, and its DF cannot equal the unchanged pinned physical descendant on every free source coefficient.",
        });
        fs::write(path, serde_json::to_vec_pretty(&data).unwrap()).unwrap();
    }
}

#[test]
fn trace_compensator_joins_bare_rarita_and_pure_primitive_descendant() {
    use crate::eleven_dimensional_superderivative_normal_form::FormalMomentumMonomial;

    // Chi is a separate odd 32. It enters only Z through W^2 chi.
    // A continues to use the 1408+320, so Chi has no four-form response.
    let rarita = target_sector_complex(TargetSector::RaritaSchwinger);
    let mut eps_checks = 0;
    for epsilon in 0..S {
        let input = SpinForm::from([(epsilon, ExactQi::one().scaled(&rr(1, 4)))]);
        let z = act::<true>(&act::<true>(&input, 0), 1);
        let mut actual = Formal::new();
        for a in 0..V {
            let d = scale(momentum_wedge(&z, 2, a), r(-1));
            let split = split_three_form_potential(&d);
            assert!(split.primitive_three.is_empty() && split.primitive_two.is_empty());
            assert_eq!(
                split.gravitino_potential,
                momentum_wedge(&SpinForm::from([(epsilon, ExactQi::one())]), 0, a)
            );
            let mut powers = [0; V];
            powers[a] = 1;
            let m = OrderedSuperderivativeMonomial {
                exterior_spinor_mask: 0,
                momentum: FormalMomentumMonomial { exponents: powers },
            };
            actual.extend(
                split
                    .gravitino_potential
                    .into_iter()
                    .map(|(row, z)| ((row, m.clone()), z)),
            );
            eps_checks += 1;
        }
        let expected = rarita
            .gauge
            .column_terms(epsilon)
            .into_iter()
            .map(|(row, t)| {
                (
                    (
                        row,
                        OrderedSuperderivativeMonomial {
                            exterior_spinor_mask: 0,
                            momentum: FormalMomentumMonomial {
                                exponents: t.monomial.exponents.map(u16::from),
                            },
                        },
                    ),
                    ExactQi {
                        real: rr(t.real_numerator, t.real_denominator),
                        imaginary: rr(t.imaginary_numerator, t.imaginary_denominator),
                    },
                )
            })
            .collect::<Formal>();
        assert_eq!(actual, expected);
    }

    // On B, all three spectral components of C^-1 D B are now supplied
    // to Z, although A is still built from the first two only.
    let weights = [rr(25, 28), rr(11, 8), r(0)];
    let mut chi_nonzero = 0;
    for b in 0..55 {
        assert_eq!(
            shifted_parent_response(b, weights),
            literal_target_column(b)
        );
        for d in 0..S {
            let db = charge_transport(&SpinForm::from([(b * S + d, ExactQi::one())]), -1);
            let p2 = band(&db, 2, 2);
            let chi_b = scale(act::<false>(&act::<false>(&p2, 2), 1), rr(1, 220));
            assert!(!chi_b.is_empty());
            chi_nonzero += 1;
            let du0 = scale(band(&db, 2, 0), weights[0]);
            let du1 = scale(band(&db, 2, 1), weights[1]);
            let mut dz = scale(du0, rr(28, 25));
            axpy(&mut dz, &du1, rr(8, 11));
            axpy(&mut dz, &act::<true>(&act::<true>(&chi_b, 0), 1), r(1));
            assert_eq!(dz, db);
        }
    }

    // Establish injectivity of the full W^2 from spinor one-forms.
    // This is needed to prove exactness of the lifted reducibility tower.
    for i in 0..V * S {
        let v = SpinForm::from([(i, ExactQi::one())]);
        let w2 = act::<true>(&act::<true>(&v, 1), 2);
        let term = act::<false>(&act::<false>(&w2, 3), 2);
        let mut expected = scale(v.clone(), r(144));
        axpy(&mut expected, &act::<true>(&act::<false>(&v, 1), 0), r(36));
        assert_eq!(term, expected);
    }
    let form = target_sector_complex(TargetSector::FourForm);
    assert_eq!(form.reducibility.len(), 2);
    assert!(form.gauge.multiply(&form.reducibility[1]).is_zero());
    assert!(
        form.reducibility[1]
            .multiply(&form.reducibility[0])
            .is_zero()
    );

    // U, not Chi, supplies the independent physical gravitino jets.
    // Nonzero representatives in both multiplicity-one Spin(11) types
    // certify full value reachability at the highest D^2 band.
    let mut witness = BTreeMap::new();
    'outer: for j in [0, 1] {
        for key in [0, 7, 35, 119] {
            let u = band(&SpinForm::from([(key, ExactQi::one())]), 2, j);
            let a = source_potential(&u);
            if let Some(((row, m), z)) = a.first_key_value() {
                witness.entry("A3").or_insert_with(||serde_json::json!({
                    "source_band":j,"seed":key,"D_mask":m.exterior_spinor_mask,"row":row,
                    "qi":[*z.real.numer(),*z.real.denom(),*z.imaginary.numer(),*z.imaginary.denom()]
                }));
            }
            for (mask, da) in fundamental_derivative_pairs(&a) {
                let x = split_three_form_potential(&da);
                for (name, register) in [
                    (
                        "Rarita_gamma_traceless_320",
                        band(&x.gravitino_potential, 1, 0),
                    ),
                    (
                        "Rarita_gamma_trace_32",
                        act::<false>(&x.gravitino_potential, 1),
                    ),
                    ("primitive_three_3520", x.primitive_three),
                    ("primitive_two_1408", x.primitive_two),
                ] {
                    if let Some((&row, z)) = register.first_key_value() {
                        witness.entry(name).or_insert_with(||serde_json::json!({
                            "source_band":j,"seed":key,"D_mask":mask,"row":row,
                            "qi":[*z.real.numer(),*z.real.denom(),*z.imaginary.numer(),*z.imaginary.denom()]
                        }));
                    }
                }
                if witness.len() == 5 {
                    break 'outer;
                }
            }
        }
    }
    assert_eq!(witness.len(), 5);
    if let Some(out) = std::env::var_os("ADYNKRA_FK_TRACE_COMPENSATOR_RECEIPT") {
        let receipt = serde_json::json!({
            "schema":"11d-trace-compensated-twoform-physical-gauge-v1",
            "additional_source_reps":[1408,320,32],
            "source_lift_B":["delta U=(25/28 P0+11/8 P1) C^-1 D B","delta chi=T^2 P2 C^-1 DB/220"],
            "source_lift_epsilon":"delta chi=epsilon/4",
            "potential_split":"C^-1 D A - p wedge (Z_U+W^2 chi)",
            "B_target_columns":55,
            "B_derivative_columns_reconstructing_full_Z":chi_nonzero,
            "epsilon_axis_columns_reproducing_literal_target":eps_checks,
            "W2_injectivity_basis_columns":V*S,
            "highest_jet_nonzero_irrep_witnesses":witness,
            "boundary":"Auxiliary-extended source with exact completed gauge arrows and strict primitive descendant. No unchanged descendant or off-shell component action is claimed."
        });
        fs::write(out, serde_json::to_vec_pretty(&receipt).unwrap()).unwrap();
    }
}

#[test]
fn trace_compensated_bottom_equation_space_is_physical_but_not_q_stable() {
    use crate::eleven_dimensional_free_complex::{
        NULL_MOMENTUM, gravitino_complex, graviton_complex, three_form_complex,
    };
    let metric_path = std::env::var_os("ADYNKRA_FK_DUAL_COMPLETE_JET_RECEIPT");
    let primitive_path = std::env::var_os("ADYNKRA_FK_TRACE_COMPENSATOR_JET_RECEIPT");
    let fingerprints = match (metric_path, primitive_path) {
        (Some(h), Some(u)) => {
            let hb = fs::read(h).unwrap();
            let ub = fs::read(u).unwrap();
            let hv: serde_json::Value = serde_json::from_slice(&hb).unwrap();
            let uv: serde_json::Value = serde_json::from_slice(&ub).unwrap();
            assert_eq!(hv["metric_rank"], 66);
            assert_eq!(
                uv["schema"],
                "11d-trace-compensated-twoform-physical-gauge-v1"
            );
            assert_eq!(
                uv["highest_jet_nonzero_irrep_witnesses"]
                    .as_object()
                    .unwrap()
                    .len(),
                5
            );
            Some([
                format!("{:x}", Sha256::digest(hb)),
                format!("{:x}", Sha256::digest(ub)),
            ])
        }
        (None, None) => None,
        _ => panic!("supply both old metric and new primitive jet receipts"),
    };
    // Independently check the standard null momentum Euler modules.
    let metric = graviton_complex(NULL_MOMENTUM);
    let form = three_form_complex(NULL_MOMENTUM);
    let fermion = gravitino_complex(NULL_MOMENTUM);
    let powers = [(66, 11, 44), (165, 45, 84), (352, 32, 128)];
    let mut ranks = Vec::new();
    for (c, (dim, gauge, physical)) in [&metric, &form, &fermion].into_iter().zip(powers) {
        assert_eq!(c.gauge.rows(), dim);
        assert!(c.curvature.multiply(&c.gauge).is_zero());
        assert!(c.euler_lagrange.multiply(&c.gauge).is_zero());
        assert_eq!(c.gauge.rank(), gauge);
        let e = c.euler_lagrange.rank();
        assert_eq!(dim - e - gauge, physical);
        ranks.push([dim, gauge, e, physical]);
    }

    // C Gamma^mu is symmetric. An independent superspace realization
    // Q=partial-(i/2) C Gamma^mu theta p_mu and
    // D=partial+(i/2) C Gamma^mu theta p_mu therefore anticommutes for all
    // 32 charges and all derivative/translation labels.
    let c = real_charge();
    let g = real_gammas();
    let mut anti = 0;
    for mu in 0..V {
        for a in 0..S {
            for b in 0..S {
                let get = |a: usize, b: usize| {
                    (0..S)
                        .map(|j| i64::from(c[a][j]) * i64::from(g[mu][j][b]))
                        .sum::<i64>()
                };
                assert_eq!(get(a, b), get(b, a));
                anti += 1;
            }
        }
    }

    // Pick the independent scalar D0 jet with both the scalar value and
    // H zero. The primitive source top symbol, independently proved
    // surjective, can cancel all A, psi, and auxiliary bottom values.
    // It never enters the metric, whose Q0 translate is pure scale.
    let mut h = Vec::new();
    let mut index = 0;
    for a in 0..V {
        for b in a..V {
            if a == b {
                h.push((index, -2 * lorentz_sign(a)));
            }
            index += 1;
        }
    }
    let pairs = lexicographic_combinations(2);
    let p02 = pairs.iter().position(|x| x == &[0, 2]).unwrap();
    let r0202 = h.into_iter().fold(ExactQi::zero(), |mut s, (col, v)| {
        let z = metric.curvature.coefficient(p02 * 55 + p02, col);
        s.add_assign(
            &ExactQi {
                real: rr(z.real_numerator, z.real_denominator),
                imaginary: rr(z.imaginary_numerator, z.imaginary_denominator),
            }
            .scaled(&r(v)),
        );
        s
    });
    assert_eq!(r0202, ExactQi::from_integer(-2));
    if let Some(out) = std::env::var_os("ADYNKRA_FK_TRACE_COMPENSATED_JET_COMPLEX_RECEIPT") {
        let receipt = serde_json::json!({
            "schema":"11d-trace-compensated-bottom-jet-equation-complex-v1",
            "source_rank_receipts_sha256":fingerprints.expect("bind symbol proofs for physical statement"),
            "reference_null_covector":NULL_MOMENTUM,
            "standard_equations":[
                {"sector":"graviton","field_gauge_euler_physical":ranks[0]},
                {"sector":"three-form","field_gauge_euler_physical":ranks[1]},
                {"sector":"Rarita-Schwinger","field_gauge_euler_physical":ranks[2]}
            ],
            "primitive_bottom_auxiliary_coordinates":3520+1408,
            "joint_reachable_bottom_coordinates":66+165+352+3520+1408,
            "formal_Q_D_anticommutator_coefficients_checked":anti,
            "bottom_invisible_seed":"independent scale D0 plus a compensating U jet for all A3, psi,U3,U2 values; H=0",
            "R_0202_after_Q0":[-2,1],
            "scope":"Pointwise equation complex and failure of a single-evaluation Q quotient. Does not assert full on-shell superfield preimage or an off-shell component action."
        });
        fs::write(out, serde_json::to_vec_pretty(&receipt).unwrap()).unwrap();
    }
}

#[test]
fn export_trace_compensated_null_clifford_section_fixture() {
    let Some(out) = std::env::var_os("ADYNKRA_FK_NULL_CLIFFORD_SECTION_FIXTURE") else {
        return;
    };
    let one = CanonicalSuperPolynomial::scalar(ExactQi::one());
    let d = (0..S)
        .map(|j| left_multiply_d(j, &one).unwrap())
        .collect::<Vec<_>>();
    let mut null_bracket = vec![vec![0i64; S]; S];
    for a in 0..S {
        for b in 0..S {
            let mut p = left_multiply_d(a, &d[b]).unwrap();
            p.add_assign(&left_multiply_d(b, &d[a]).unwrap());
            for (m, z) in p.terms {
                assert_eq!(m.exterior_spinor_mask, 0);
                assert_eq!(z.real, r(0));
                assert_eq!(*z.imaginary.denom(), 1);
                if m.momentum.exponents[0] == 1 || m.momentum.exponents[1] == 1 {
                    null_bracket[a][b] += *z.imaginary.numer();
                }
            }
        }
    }
    let mut trace = Vec::new();
    for i in 0..55 * S {
        let t = act::<false>(&act::<false>(&SpinForm::from([(i, ExactQi::one())]), 2), 1);
        assert_eq!(t.len(), 1);
        let (row, z) = t.into_iter().next().unwrap();
        assert_eq!(z.imaginary, r(0));
        assert_eq!(*z.real.denom(), 1);
        trace.push([row as i64, *z.real.numer()]);
    }
    let payload = serde_json::json!({
        "schema":"11d-trace-compensated-null-clifford-section-fixture-v1",
        "reference_momentum":[1,1,0,0,0,0,0,0,0,0,0],
        "D_bracket_imaginary_coefficients":null_bracket,
        "T2_twoform_columns":trace,
        "gamma_columns":gamma_columns(),
        "C_inverse_columns":(0..S).map(|d| {
            (0..S).find_map(|a| {
                let c=real_charge()[a][d];
                (c!=0).then_some((a,-c))
            }).unwrap()
        }).collect::<Vec<_>>(),
        "A3_operator_scale":"i/16",
    });
    fs::write(out, serde_json::to_vec(&payload).unwrap()).unwrap();
}
