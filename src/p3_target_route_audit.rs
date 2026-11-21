//! Check whether the highest-target-only curvature routing preserves a
//! known pure gauge, independently of the cubic or leading CUDA projectors.

use super::*;

#[test]
fn highest_target_truncation_does_not_preserve_vector_gauge_hook_descent() {
    use crate::eleven_dimensional_b5_majorana_target_join::exact_target_join;
    use crate::eleven_dimensional_bridge::{
        vector_spinor_target_basis_states, vector_spinor_target_dual_basis_states,
    };
    let full = vector_spinor_target_basis_states();
    let dual = vector_spinor_target_dual_basis_states();
    let highest = full
        .iter()
        .find(|s| s.pbw_word_simple_roots.is_empty())
        .unwrap();
    let form = &dual[highest.ordinal];
    assert_eq!(highest.raw_terms.len(), 1);
    assert_eq!(form.raw_terms.len(), 1);
    let vector = &highest.raw_terms[0];
    let functional = &form.raw_terms[0];
    assert_eq!(vector.vector_weight_index, functional.vector_weight_index);
    assert_eq!(vector.spinor_weight_index, functional.spinor_weight_index);
    assert_ne!(functional.vector_weight_index, 10);
    assert_eq!(
        rr(vector.numerator, vector.denominator) * rr(functional.numerator, functional.denominator),
        r(1)
    );
    let v_weight = vector.vector_weight_index;
    let s_weight = vector.spinor_weight_index;
    let j = exact_target_join();
    let from_join =
        |value: crate::eleven_dimensional_b5_majorana_target_join::ExactGaussian| ExactQi {
            real: value.re,
            imaginary: value.im,
        };
    let mut embedding = Vec::new();
    let mut covector = Vec::new();
    for v in 0..VECTOR_DIMENSION {
        for s in 0..SPINOR_DIMENSION {
            let e = from_join(
                j.upper_vector_to_lorentz[v][v_weight].clone()
                    * j.spinor_to_majorana[s][s_weight].clone(),
            );
            if !e.is_zero() {
                embedding.push((v, s, e));
            }
            let d = from_join(
                j.lorentz_to_upper_vector[v_weight][v].clone()
                    * j.majorana_to_spinor[s_weight][s].clone(),
            );
            if !d.is_zero() {
                covector.push((v, s, d));
            }
        }
    }
    let mut pairing = ExactQi::zero();
    for (v, s, coefficient) in &embedding {
        for (wv, ws, dual_coefficient) in &covector {
            if (v, s) == (wv, ws) {
                pairing.add_assign(&coefficient.multiply(dual_coefficient));
            }
        }
    }
    assert_eq!(pairing, ExactQi::one());

    // These are stable exterior degree-two coefficients of the linear
    // vector trial, so no ambiguous Clifford-axis overlap is involved.
    let g = real_gammas();
    let mut witness = None;
    for xi in 0..VECTOR_DIMENSION {
        for (low, high) in [(0, 17), (0, 24), (3, 16), (11, 29)] {
            let mut full_jet = BTreeMap::new();
            for (d, e, sign) in [(high, low, 1), (low, high, -1)] {
                add_sparse(
                    &mut full_jet,
                    dh_index(d, e, xi),
                    ExactQi::from_integer(sign),
                );
                for v in 0..VECTOR_DIMENSION {
                    for s in 0..SPINOR_DIMENSION {
                        let trace: i64 = (0..SPINOR_DIMENSION)
                            .map(|t| i64::from(g[v][s][t]) * i64::from(g[xi][t][e]))
                            .sum();
                        if trace != 0 {
                            let time_sign = if xi == 0 { -1 } else { 1 };
                            add_sparse(
                                &mut full_jet,
                                dh_index(d, s, v),
                                ExactQi::from_rational(-sign * time_sign * trace, 11),
                            );
                        }
                    }
                }
            }
            let true_hook = apply_primal_leading_x(&full_jet);
            assert!(true_hook.x_two_11000.is_empty() && true_hook.x_five_10002.is_empty());
            for d in [low, high] {
                for output in 0..SPINOR_DIMENSION {
                    let mut tr = ExactQi::zero();
                    for v in 0..VECTOR_DIMENSION {
                        for s in 0..SPINOR_DIMENSION {
                            if let Some(value) = full_jet.get(&dh_index(d, s, v)) {
                                let eta = if v == 0 { -1 } else { 1 };
                                tr.add_assign(&value.scaled(&r(eta * i64::from(g[v][output][s]))));
                            }
                        }
                    }
                    assert!(tr.is_zero(), "vector gauge jet escaped the 320");
                }
            }
            let mut cut_jet = BTreeMap::new();
            for d in [low, high] {
                let mut a = ExactQi::zero();
                for (v, s, coefficient) in &covector {
                    if let Some(value) = full_jet.get(&dh_index(d, *s, *v)) {
                        a.add_assign(&coefficient.multiply(value));
                    }
                }
                for (v, s, coefficient) in &embedding {
                    add_sparse(&mut cut_jet, dh_index(d, *s, *v), coefficient.multiply(&a));
                }
            }
            let hook = apply_primal_leading_x(&cut_jet);
            if let (Some((a, x)), Some((b, y))) = (
                hook.x_two_11000.iter().next(),
                hook.x_five_10002.iter().next(),
            ) {
                witness = Some(((xi, low, high, *a, x.clone(), *b, y.clone()), full_jet));
                break;
            }
        }
        if witness.is_some() {
            break;
        }
    }
    let (witness, full_jet) =
        witness.expect("highest-target truncation preserved every selected vector gauge jet");
    assert_eq!(
        witness,
        (
            0,
            0,
            17,
            0,
            ExactQi::from_rational(-9, 640),
            54,
            ExactQi::from_rational(-1, 384).times_i(),
        )
    );
    // Streaming the row after F_X needs coefficients from multiple target
    // states. Reconstruct the entire known jet in the checked 320 basis,
    // then verify that the nonzero highest-state contribution cancels in
    // the actual row sum.
    let mut reconstructed = BTreeMap::new();
    let mut sum_two = ExactQi::zero();
    let mut sum_five = ExactQi::zero();
    let mut contributing_states = BTreeSet::new();
    let mut row_support = [BTreeSet::new(), BTreeSet::new()];
    for d in [witness.1, witness.2] {
        let mut h = BTreeMap::<usize, ExactQi>::new();
        for wv in 0..VECTOR_DIMENSION {
            for ws in 0..SPINOR_DIMENSION {
                for v in 0..VECTOR_DIMENSION {
                    for s in 0..SPINOR_DIMENSION {
                        let Some(value) = full_jet.get(&dh_index(d, s, v)) else {
                            continue;
                        };
                        let d = from_join(
                            j.lorentz_to_upper_vector[wv][v].clone()
                                * j.majorana_to_spinor[ws][s].clone(),
                        );
                        add_sparse(&mut h, wv * SPINOR_DIMENSION + ws, d.multiply(value));
                    }
                }
            }
        }
        for (state, form) in full.iter().zip(&dual) {
            let mut scalar = ExactQi::zero();
            for term in &form.raw_terms {
                let v = term.vector_weight_index;
                if let Some(value) = h.get(&(v * SPINOR_DIMENSION + term.spinor_weight_index)) {
                    let norm = if v == 10 { 2 } else { 1 };
                    scalar.add_assign(&value.scaled(&rr(term.numerator * norm, term.denominator)));
                }
            }
            let mut unit_jet = BTreeMap::new();
            for term in &state.raw_terms {
                let (wv, ws) = (term.vector_weight_index, term.spinor_weight_index);
                for v in 0..VECTOR_DIMENSION {
                    for s in 0..SPINOR_DIMENSION {
                        let raw = from_join(
                            j.upper_vector_to_lorentz[v][wv].clone()
                                * j.spinor_to_majorana[s][ws].clone(),
                        )
                        .scaled(&rr(term.numerator, term.denominator));
                        add_sparse(&mut unit_jet, dh_index(d, s, v), raw);
                    }
                }
            }
            for (&key, value) in &unit_jet {
                add_sparse(&mut reconstructed, key, value.multiply(&scalar));
            }
            let readout = apply_primal_leading_x(&unit_jet);
            for (which, value) in [
                readout.x_two_11000.get(&witness.3),
                readout.x_five_10002.get(&witness.5),
            ]
            .into_iter()
            .enumerate()
            {
                if let Some(value) = value {
                    row_support[which].insert(state.ordinal);
                    if !scalar.is_zero() {
                        contributing_states.insert(state.ordinal);
                        let sum = if which == 0 {
                            &mut sum_two
                        } else {
                            &mut sum_five
                        };
                        sum.add_assign(&value.multiply(&scalar));
                    }
                }
            }
        }
    }
    assert_eq!(reconstructed, full_jet);
    assert!(sum_two.is_zero() && sum_five.is_zero());
    assert!(contributing_states.contains(&highest.ordinal) && contributing_states.len() > 1);
    eprintln!(
        "post-hook rows target support (two derivative labels) = {:?}; contributing states on this gauge trial = {:?}",
        row_support.map(|s| s.len()),
        contributing_states
    );
    eprintln!(
        "highest={} v={v_weight} s={s_weight} exact_gauge_truncation_witness={witness:?}",
        highest.ordinal
    );
}
