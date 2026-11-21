//! A post-curvature highest-weight row, not a pre-curvature truncation.
//! Form slots are covariant, and the last vector slot is contravariant.

use super::*;
use crate::eleven_dimensional_b5_majorana_target_join::ExactGaussian as JoinQi;
use crate::eleven_dimensional_bridge::vector_spinor_target_basis_states;

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct HighestHookInputTerm {
    pub target_ordinal: usize,
    pub derivative: usize,
    pub coefficient: ExactQi,
}

#[derive(Clone, Debug)]
pub(crate) struct HighestHookReadout {
    pub cartesian_covector: BTreeMap<usize, ExactQi>,
    pub target_terms: Vec<HighestHookInputTerm>,
}

fn from_join(value: JoinQi) -> ExactQi {
    ExactQi {
        real: value.re,
        imaginary: value.im,
    }
}

fn determinant(small: &[Vec<ExactQi>]) -> ExactQi {
    if small.is_empty() {
        return ExactQi::one();
    }
    let mut det = ExactQi::zero();
    for (at, coefficient) in small[0].iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let rest = small
            .iter()
            .skip(1)
            .map(|row| {
                row.iter()
                    .enumerate()
                    .filter(|(column, _)| *column != at)
                    .map(|(_, value)| value.clone())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let sign = if at % 2 == 0 { 1 } else { -1 };
        det.add_assign(&coefficient.multiply(&determinant(&rest)).scaled(&r(sign)));
    }
    det
}

#[cfg(test)]
fn pair(row: &BTreeMap<usize, ExactQi>, values: &BTreeMap<usize, ExactQi>) -> ExactQi {
    let mut result = ExactQi::zero();
    for (index, a) in row {
        if let Some(b) = values.get(index) {
            result.add_assign(&a.multiply(b));
        }
    }
    result
}

/// Select (e_1 wedge ... wedge e_degree) tensor e_1 after the complete hook.
/// Pull back the row through the full symbol and retain every nonzero target
/// coefficient. The independent direct-hook test checks the resulting row.
pub(crate) fn highest_hook_readout(degree: usize) -> Result<HighestHookReadout, String> {
    if degree != 2 && degree != 5 {
        return Err("unsupported hook degree".into());
    }
    let join = cached_b5_majorana_target_join();
    let weights: Vec<_> = (0..degree).map(|j| 2 * j).collect();
    let masks = masks_of_degree(degree);
    let mut form_coefficients = BTreeMap::new();
    let mut cartesian = BTreeMap::new();
    for (position, &mask) in masks.iter().enumerate() {
        let axes = (0..VECTOR_DIMENSION)
            .filter(|j| mask & (1_u16 << j) != 0)
            .collect::<Vec<_>>();
        let matrix = weights
            .iter()
            .map(|&w| {
                axes.iter()
                    .map(|&axis| {
                        from_join(join.lorentz_to_upper_vector[w][axis].clone())
                            .scaled(&r(lorentz_sign(axis)))
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let value = determinant(&matrix);
        if value.is_zero() {
            continue;
        }
        form_coefficients.insert(mask, value.clone());
        for c in 0..VECTOR_DIMENSION {
            let vector = from_join(join.lorentz_to_upper_vector[0][c].clone());
            add_sparse(
                &mut cartesian,
                position * VECTOR_DIMENSION + c,
                value.multiply(&vector),
            );
        }
    }
    if cartesian.is_empty() {
        return Err("empty highest hook covector".into());
    }

    // Compare the covector before and after the entire conventional projector.
    // This proves that removed trace and totally exterior tensors have
    // identically zero pairing with the selected post-hook row.
    let projector = hook_projector_operator(degree);
    for (input, column) in projector.columns.iter().enumerate() {
        let mut projected = ExactQi::zero();
        for entry in column {
            if let Some(value) = cartesian.get(&entry.row) {
                projected.add_assign(&value.multiply(&entry.coefficient));
            }
        }
        let expected = cartesian.get(&input).cloned().unwrap_or_else(ExactQi::zero);
        if projected != expected {
            return Err(format!("highest hook fails projector at {degree}:{input}"));
        }
    }

    // Contract the covector with the exact gamma word, then transport its
    // two spinor slots. The output vector factor pairs to delta_{v,0}.
    let mut gamma = vec![vec![ExactQi::zero(); SPINOR_DIMENSION]; SPINOR_DIMENSION];
    for (mask, value) in form_coefficients {
        let indices = (0..VECTOR_DIMENSION)
            .filter(|j| mask & (1_u16 << j) != 0)
            .collect::<Vec<_>>();
        let mut value = value.scaled(&rr(1, 16));
        if degree == 5 {
            value = value.times_i();
        }
        if (mask >> 1).count_ones() & 1 != 0 {
            value = value.scaled(&r(-1));
        }
        let word = raised_gamma(&indices);
        for a in 0..SPINOR_DIMENSION {
            for b in 0..SPINOR_DIMENSION {
                if word[a][b] != 0 {
                    gamma[a][b].add_assign(&value.scaled(&r(i64::from(word[a][b]))));
                }
            }
        }
    }
    let spinors = (0..SPINOR_DIMENSION)
        .map(|weight| {
            (0..SPINOR_DIMENSION)
                .filter_map(|a| {
                    let value = from_join(join.spinor_to_majorana[a][weight].clone());
                    (!value.is_zero()).then_some((a, value))
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut primal = vec![vec![ExactQi::zero(); SPINOR_DIMENSION]; SPINOR_DIMENSION];
    for (f, left) in spinors.iter().enumerate() {
        for (s, right) in spinors.iter().enumerate() {
            for (a, x) in left {
                for (b, y) in right {
                    if !gamma[*a][*b].is_zero() {
                        primal[f][s].add_assign(&gamma[*a][*b].multiply(&x.multiply(y)));
                    }
                }
            }
        }
    }
    let mut target_terms = Vec::new();
    for state in vector_spinor_target_basis_states() {
        for f in 0..SPINOR_DIMENSION {
            let mut coefficient = ExactQi::zero();
            for term in &state.raw_terms {
                if term.vector_weight_index == 0 {
                    coefficient.add_assign(
                        &primal[f][term.spinor_weight_index]
                            .scaled(&rr(term.numerator, term.denominator)),
                    );
                }
            }
            if !coefficient.is_zero() {
                target_terms.push(HighestHookInputTerm {
                    target_ordinal: state.ordinal,
                    derivative: f,
                    coefficient,
                });
            }
        }
    }
    if target_terms.is_empty() {
        return Err("highest hook has zero target pullback".into());
    }
    Ok(HighestHookReadout {
        cartesian_covector: cartesian,
        target_terms,
    })
}

/// Bind the single valid post-hook row to the highest coordinate carried
/// by the existing column stream. Prove that the matched vector gauge is
/// killed at this row, including the momentum term from D_h squared.
pub(crate) fn physical_x5_highest_binding() -> Result<HighestHookReadout, String> {
    let readout = highest_hook_readout(5)?;
    if readout.target_terms
        != [HighestHookInputTerm {
            target_ordinal: 319,
            derivative: 0,
            coefficient: ExactQi::one(),
        }]
    {
        return Err("unexpected highest hook input support or normalization".into());
    }
    let highest = vector_spinor_target_basis_states()
        .into_iter()
        .find(|s| s.pbw_word_simple_roots.is_empty())
        .ok_or("missing 320 highest state")?;
    let dual = crate::eleven_dimensional_bridge::vector_spinor_target_dual_basis_states();
    for state in [&highest, &dual[highest.ordinal]] {
        if state.ordinal != 319
            || state.raw_terms.len() != 1
            || state.raw_terms[0].vector_weight_index != 0
            || state.raw_terms[0].spinor_weight_index != 0
            || state.raw_terms[0].numerator != state.raw_terms[0].denominator
        {
            return Err("320 highest coordinate no longer matches source stream".into());
        }
    }
    let join = cached_b5_majorana_target_join();
    let phi = join.majorana_to_spinor[0]
        .iter()
        .cloned()
        .map(from_join)
        .collect::<Vec<_>>();
    let vector = join.lorentz_to_upper_vector[0]
        .iter()
        .cloned()
        .map(from_join)
        .collect::<Vec<_>>();
    let gamma = real_gammas();
    let charge = real_charge();
    for intermediate in 0..SPINOR_DIMENSION {
        let mut trace_injection = ExactQi::zero();
        for v in 0..VECTOR_DIMENSION {
            for s in 0..SPINOR_DIMENSION {
                trace_injection.add_assign(
                    &vector[v]
                        .multiply(&phi[s])
                        .scaled(&r(i64::from(gamma[v][s][intermediate]))),
                );
            }
        }
        if !trace_injection.is_zero() {
            return Err("highest covector sees a gamma trace".into());
        }
    }
    for axis in 0..VECTOR_DIMENSION {
        let mut square = ExactQi::zero();
        for a in 0..SPINOR_DIMENSION {
            for b in 0..SPINOR_DIMENSION {
                let coefficient = (0..SPINOR_DIMENSION)
                    .map(|t| i64::from(charge[a][t]) * i64::from(gamma[axis][t][b]))
                    .sum();
                square.add_assign(&phi[a].multiply(&phi[b]).scaled(&r(coefficient)));
            }
        }
        if !square.is_zero() {
            return Err("highest derivative does not square to zero".into());
        }
    }
    let bracket = crate::eleven_dimensional_b5_majorana_target_join::primal_covariant_translation_weight_basis();
    if bracket
        .iter()
        .any(|axis| *axis[0][0].re.numer() != 0 || *axis[0][0].im.numer() != 0)
    {
        return Err("stream highest derivative does not square to zero".into());
    }
    Ok(readout)
}

/// Check the entire eight-term X2 row on the matched vector gauge. This
/// does not assert source-side variance or tensor routing for the 77 A's.
#[cfg(test)]
#[test]
fn highest_x2_post_hook_row_kills_vector_gauge_exactly() {
    let readout = highest_hook_readout(2).unwrap();
    let states = vector_spinor_target_basis_states();
    let reciprocal = crate::eleven_dimensional_bridge::vector_spinor_target_dual_basis_states();
    let join = cached_b5_majorana_target_join();
    let mut pairs = BTreeMap::new();
    for entry in readout.target_terms {
        for state in [
            &states[entry.target_ordinal],
            &reciprocal[entry.target_ordinal],
        ] {
            assert_eq!(state.raw_terms.len(), 1);
            assert_eq!(state.raw_terms[0].vector_weight_index, 0);
            assert_eq!(state.raw_terms[0].numerator, state.raw_terms[0].denominator);
        }
        let s = states[entry.target_ordinal].raw_terms[0].spinor_weight_index;
        assert!(
            pairs
                .insert((entry.derivative, s), entry.coefficient)
                .is_none()
        );
    }
    assert_eq!(pairs.len(), 8);
    assert!(
        pairs
            .iter()
            .all(|(&(f, s), value)| pairs.get(&(s, f)) == Some(value))
    );
    let gamma = real_gammas();
    let charge = real_charge();
    let b5 = crate::eleven_dimensional_b5_majorana_target_join::primal_covariant_translation_weight_basis();
    let vector = join.lorentz_to_upper_vector[0]
        .iter()
        .cloned()
        .map(from_join)
        .collect::<Vec<_>>();
    let spinors = (0..8)
        .map(|s| {
            join.majorana_to_spinor[s]
                .iter()
                .cloned()
                .map(from_join)
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    for (&(f, s), _) in &pairs {
        // All eight H covectors kill the gamma-trace part of the projected
        // vector gauge. Thus the bare gauge derivative on that coordinate
        // has precisely spinor label s, with a common vector factor.
        for t in 0..SPINOR_DIMENSION {
            let mut trace = ExactQi::zero();
            for v in 0..VECTOR_DIMENSION {
                for b in 0..SPINOR_DIMENSION {
                    trace.add_assign(
                        &vector[v]
                            .multiply(&spinors[s][b])
                            .scaled(&r(i64::from(gamma[v][b][t]))),
                    );
                }
            }
            assert!(trace.is_zero());
        }
        for axis in 0..VECTOR_DIMENSION {
            assert!(from_join(b5[axis][f][s].clone()).is_zero());
            let mut cartesian = ExactQi::zero();
            for a in 0..SPINOR_DIMENSION {
                for b in 0..SPINOR_DIMENSION {
                    let bracket = (0..SPINOR_DIMENSION)
                        .map(|t| i64::from(charge[a][t]) * i64::from(gamma[axis][t][b]))
                        .sum();
                    cartesian
                        .add_assign(&spinors[f][a].multiply(&spinors[s][b]).scaled(&r(bracket)));
                }
            }
            assert!(cartesian.is_zero());
        }
    }
}

#[cfg(test)]
#[test]
fn complete_highest_x5_row_kills_vector_gauge_in_both_weyl_bands() {
    assert_eq!(
        physical_x5_highest_binding()
            .unwrap()
            .cartesian_covector
            .len(),
        64
    );
}

#[cfg(test)]
#[test]
fn physical_highest_hook_readout_selects_after_the_full_projector() {
    let states = vector_spinor_target_basis_states();
    let j = cached_b5_majorana_target_join();
    for degree in [2, 5] {
        let readout = highest_hook_readout(degree).unwrap();
        assert_eq!(readout.target_terms.len(), if degree == 2 { 8 } else { 1 });
        let mut seen = BTreeSet::new();
        for term in &readout.target_terms {
            let state = &states[term.target_ordinal];
            assert!(seen.insert(term.target_ordinal));
            assert_eq!(state.raw_terms.len(), 1);
            let mut jet = BTreeMap::new();
            for raw in &state.raw_terms {
                for d in 0..SPINOR_DIMENSION {
                    for h in 0..SPINOR_DIMENSION {
                        for v in 0..VECTOR_DIMENSION {
                            let value = j.spinor_to_majorana[d][term.derivative].clone()
                                * j.spinor_to_majorana[h][raw.spinor_weight_index].clone()
                                * j.upper_vector_to_lorentz[v][raw.vector_weight_index].clone();
                            add_sparse(
                                &mut jet,
                                dh_index(d, h, v),
                                from_join(value).scaled(&rr(raw.numerator, raw.denominator)),
                            );
                        }
                    }
                }
            }
            let image = apply_primal_leading_x(&jet);
            let observed = pair(
                &readout.cartesian_covector,
                if degree == 2 {
                    &image.x_two_11000
                } else {
                    &image.x_five_10002
                },
            );
            assert_eq!(observed, term.coefficient);
        }
        eprintln!(
            "physical post-hook degree={degree} Cartesian_support={} target_terms={:?}",
            readout.cartesian_covector.len(),
            readout.target_terms
        );
        if degree == 5 {
            assert_eq!(readout.target_terms[0].target_ordinal, 319);
            assert_eq!(readout.target_terms[0].derivative, 0);
        }
    }
}

#[cfg(test)]
#[test]
fn highest_x2_readout_targets_have_exact_short_lowering_routes() {
    let rows = highest_hook_readout(2).unwrap().target_terms;
    let states = vector_spinor_target_basis_states();
    let mut report = Vec::new();
    for row in rows {
        let state = &states[row.target_ordinal];
        let mut spinor = 0_usize;
        for &root in &state.pbw_word_simple_roots {
            assert!((3..=5).contains(&root), "row left the short-root subsystem");
            if root == 5 {
                assert_eq!(spinor & 1, 0);
                spinor |= 1;
            } else {
                let right = 4 - usize::from(root);
                let adjacent = 3 << right;
                assert_eq!(spinor & adjacent, 1 << right);
                spinor ^= adjacent;
            }
        }
        assert_eq!(state.raw_terms.len(), 1);
        let raw = &state.raw_terms[0];
        assert_eq!(
            (raw.vector_weight_index, raw.spinor_weight_index),
            (0, spinor)
        );
        assert_eq!(raw.numerator, raw.denominator);
        assert_eq!(row.derivative ^ spinor, 7);
        report.push((row.target_ordinal, state.pbw_word_simple_roots.clone()));
    }
    assert_eq!(report.len(), 8);
    eprintln!("post-hook X2 target lowering routes={report:?}");
}

/// Export the two actual post-hook rows in the matched lower-spinor
/// variables and certify their conversion to the primal stream convention.
/// This lets physical component witnesses use the same rows as the rank test.
#[cfg(test)]
#[test]
fn physical_highest_hook_rows_in_matched_lower_spinor_coordinates() {
    let charge = real_charge();
    let inverse: [(usize, i64); SPINOR_DIMENSION] = std::array::from_fn(|s| {
        let i = (0..SPINOR_DIMENSION).find(|&j| charge[j][s] != 0).unwrap();
        (i, -i64::from(charge[i][s]))
    });
    let mut sections = Vec::new();
    for degree in [2, 5] {
        let head = highest_hook_readout(degree).unwrap();
        let gamma = gamma_dh_operator(degree);
        let masks = masks_of_degree(degree);
        let source_factor = if degree == 5 {
            ExactQi::from_rational(1, 16).times_i()
        } else {
            ExactQi::from_rational(1, 16)
        };
        let mut raw = Vec::new();
        for d in 0..SPINOR_DIMENSION {
            for h in 0..SPINOR_DIMENSION {
                for v in 0..VECTOR_DIMENSION {
                    let col = dh_index(d, h, v);
                    let pd = inverse[d];
                    let ph = inverse[h];
                    let pcol = dh_index(pd.0, ph.0, v);
                    let mut dual_value = ExactQi::zero();
                    let mut primal_value = ExactQi::zero();
                    for entry in &gamma.columns[col] {
                        if let Some(c) = head.cartesian_covector.get(&entry.row) {
                            dual_value.add_assign(&c.multiply(&entry.coefficient));
                        }
                    }
                    for entry in &gamma.columns[pcol] {
                        if let Some(c) = head.cartesian_covector.get(&entry.row) {
                            let flip =
                                (masks[entry.row / VECTOR_DIMENSION] >> 1).count_ones() & 1;
                            let sign = if flip == 0 { 1 } else { -1 };
                            primal_value.add_assign(
                                &c.multiply(&entry.coefficient).scaled(&r(sign * pd.1 * ph.1)),
                            );
                        }
                    }
                    assert_eq!(dual_value, primal_value, "degree={degree}, d={d}, h={h}, v={v}");
                    if !dual_value.is_zero() {
                        let exact = dual_value.multiply(&source_factor);
                        raw.push((d, h, v, exact));
                    }
                }
            }
        }
        // Independently replay a set of nonzero entries through both
        // literal complete hook maps, including the discarded compensators.
        for (d, h, v, exact) in raw.iter().take(16) {
            let dual = BTreeMap::from([(dh_index(*d, *h, *v), ExactQi::one())]);
            let pd = inverse[*d];
            let ph = inverse[*h];
            let primal = BTreeMap::from([(
                dh_index(pd.0, ph.0, *v),
                ExactQi::from_integer(pd.1 * ph.1),
            )]);
            for image in [apply_leading_physical_x(&dual), apply_primal_leading_x(&primal)] {
                let observed = pair(
                    &head.cartesian_covector,
                    if degree == 5 {
                        &image.x_five_10002
                    } else {
                        &image.x_two_11000
                    },
                );
                assert_eq!(&observed, exact);
            }
        }
        sections.push(serde_json::json!({
            "degree": degree,
            "Cartesian_support": head.cartesian_covector.len(),
            "checked_dual_to_primal_pullback_cells": DH_DIMENSION,
            "direct_full_hook_canaries": 16,
            "matched_lower_rows": raw.iter().map(|(d,h,v,x)| serde_json::json!([
                d,h,v,*x.real.numer(),*x.real.denom(),*x.imaginary.numer(),*x.imaginary.denom()
            ])).collect::<Vec<_>>(),
        }));
    }
    if let Some(path) = std::env::var_os("ADYNKRA_FK_PHYSICAL_HIGHEST_HOOK_MATCHED_LOWER") {
        let payload = serde_json::json!({
            "schema":"11d-highest-X2-X5-post-curvature-matched-lower-replay-v1",
            "spinor_conversion":"Both primal arguments are C inverse times the matched lower arguments.",
            "rows":sections,
        });
        std::fs::write(path, serde_json::to_vec(&payload).unwrap()).unwrap();
    }
}
