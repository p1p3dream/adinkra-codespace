//! Clifford trace quotient for the pinned linearized four-form descendant.
//!
//! On spinor-valued forms let W=Gamma_a e^a wedge, T=Gamma^a iota_a.
//! Then [T,W]=(11-2k) on degree k, and the literal pinned descendant is
//! -W^2/4. These are Lorentz operators, not a Euclidean row projection.

use super::*;

type SpinForm = BTreeMap<usize, ExactQi>;
const S: usize = SPINOR_DIMENSION;
const V: usize = VECTOR_DIMENSION;

struct Layout {
    index_to_mask: Vec<u16>,
    mask_to_index: Vec<Option<usize>>,
}

fn form_layout(k: usize) -> &'static Layout {
    static FORM: OnceLock<Vec<Layout>> = OnceLock::new();
    &FORM.get_or_init(|| {
        (0..=V)
            .map(|k| {
                let index_to_mask = lexicographic_combinations(k)
                    .into_iter()
                    .map(|v| v.into_iter().fold(0_u16, |m, a| m | (1_u16 << a)))
                    .collect::<Vec<_>>();
                let mut mask_to_index = vec![None; 1 << V];
                for (i, &m) in index_to_mask.iter().enumerate() {
                    mask_to_index[m as usize] = Some(i);
                }
                Layout {
                    index_to_mask,
                    mask_to_index,
                }
            })
            .collect()
    })[k]
}

fn gamma_columns() -> &'static [[(usize, i64); S]; V] {
    static PACKED: OnceLock<[[(usize, i64); S]; V]> = OnceLock::new();
    PACKED.get_or_init(|| {
        let g = real_gammas();
        std::array::from_fn(|a| {
            std::array::from_fn(|s| {
                let mut values = (0..S)
                    .filter(|&i| g[a][i][s] != 0)
                    .map(|i| (i, i64::from(g[a][i][s])));
                let r = values.next().unwrap();
                assert!(values.next().is_none());
                assert_eq!(r.1.abs(), 1);
                r
            })
        })
    })
}

// Internally use form-major order, for compatibility with the curl.
// D F is converted explicitly to and from the source spinor-major order.
fn act<const WEDGE: bool>(input: &SpinForm, k: usize) -> SpinForm {
    if !WEDGE && k == 0 {
        return SpinForm::new();
    }
    assert!(!WEDGE || k < V);
    let from = form_layout(k);
    let to = form_layout(if WEDGE { k + 1 } else { k - 1 });
    let mut out = SpinForm::new();
    for (&i, value) in input {
        let m = from.index_to_mask[i / S];
        for a in 0..V {
            let bit = 1_u16 << a;
            if (m & bit == 0) != WEDGE {
                continue;
            }
            let (s, coeff) = gamma_columns()[a][i % S];
            // The wedge uses a lower gamma; the contraction uses an upper
            // gamma. Their anticommutator is the natural delta.
            let eta = if WEDGE && a == 0 { -1 } else { 1 };
            let sign = if (m & (bit - 1)).count_ones() % 2 == 0 {
                1
            } else {
                -1
            };
            let target = to.mask_to_index[(m ^ bit) as usize].unwrap();
            add_sparse(
                &mut out,
                target * S + s,
                value.scaled(&r(eta * coeff * sign)),
            );
        }
    }
    out
}

fn axpy(y: &mut SpinForm, x: &SpinForm, alpha: Ratio<i64>) {
    for (&i, v) in x {
        add_sparse(y, i, v.scaled(&alpha));
    }
}

fn scale(x: SpinForm, factor: Ratio<i64>) -> SpinForm {
    if *factor.numer() == 0 {
        return SpinForm::new();
    }
    x.into_iter().map(|(i, v)| (i, v.scaled(&factor))).collect()
}

fn eigenvalue(k: usize, j: usize) -> i64 {
    (j * (V - 2 * k + j + 1)) as i64
}

/// Orthogonal only relative to the invariant Clifford decomposition. There
/// is no Euclidean dot product in the construction.
fn band(input: &SpinForm, degree: usize, j: usize) -> SpinForm {
    assert!(degree <= 5 && j <= degree);
    let mut out = input.clone();
    for m in (0..=degree).filter(|&m| m != j) {
        let lambda = eigenvalue(degree, m);
        let mut next = act::<true>(&act::<false>(&out, degree), degree - 1);
        axpy(&mut next, &out, r(-lambda));
        out = scale(next, rr(1, eigenvalue(degree, j) - lambda));
    }
    out
}

fn from_descendant(x: &SpinForm) -> SpinForm {
    let n = form_layout(4).index_to_mask.len();
    x.iter()
        .map(|(&i, v)| {
            assert!(i < n * S);
            ((i % n) * S + i / n, v.clone())
        })
        .collect()
}

fn to_descendant(x: &SpinForm) -> SpinForm {
    let n = form_layout(4).index_to_mask.len();
    x.iter()
        .map(|(&i, v)| {
            assert!(i < n * S);
            ((i % S) * n + i / S, v.clone())
        })
        .collect()
}

/// Fundamental -> dual is C; dual -> fundamental is C^-1 = -C.
/// The form coordinates are unchanged in both directions.
fn charge_transport(input: &SpinForm, sign: i64) -> SpinForm {
    let charge = real_charge();
    let mut output = SpinForm::new();
    for (&row, z) in input {
        for a in 0..S {
            let c = sign * i64::from(charge[a][row % S]);
            if c != 0 {
                add_sparse(&mut output, row / S * S + a, z.scaled(&r(c)));
            }
        }
    }
    output
}

pub(crate) struct FourFormDescendantQuotient {
    /// Gamma-traceless spinor-valued four-form, still in D F row order.
    pub primitive_four: SpinForm,
    /// Gamma-traceless spinor-valued three-form in lex form-major order.
    pub primitive_three: SpinForm,
    /// The two excluded bands embedded back into the D F register.
    pub quotient_representative: SpinForm,
    /// Exact pinned curl producing the rest in form-major two-form order.
    /// A curl so obtained need not satisfy momentum closure off the image.
    pub projected_curl: SpinForm,
}

pub(crate) fn split_descendant(input: &SpinForm) -> FourFormDescendantQuotient {
    let form = from_descendant(input);
    let upper = band(&form, 4, 0);
    let one = band(&form, 4, 1);
    let primitive_three = scale(act::<false>(&one, 4), rr(1, 5));
    let mut quotient = upper.clone();
    axpy(&mut quotient, &one, r(1));

    // For W^j u (degree four), T^2 gives
    // lambda_4(j) * lambda_3(j-1) W^(j-2) u.
    let mut curl = SpinForm::new();
    for j in 2..=4 {
        let part = band(&form, 4, j);
        let part = act::<false>(&act::<false>(&part, 4), 3);
        axpy(
            &mut curl,
            &part,
            rr(-4, eigenvalue(4, j) * eigenvalue(3, j - 1)),
        );
    }
    FourFormDescendantQuotient {
        primitive_four: to_descendant(&upper),
        primitive_three,
        quotient_representative: to_descendant(&quotient),
        projected_curl: curl,
    }
}

/// D carries the dual spinor action. Convert the derivative label before
/// comparing with the fundamental-spinor Clifford descendant map.
pub(crate) fn split_lower_spinor_descendant(input: &SpinForm) -> FourFormDescendantQuotient {
    split_descendant(&to_descendant(&charge_transport(
        &from_descendant(input),
        -1,
    )))
}

pub(crate) struct FourFormPotentialSplit {
    /// Primitive spinor-three-form, in form-major order.
    pub primitive_three: SpinForm,
    /// Primitive spinor-two-form before its Clifford wedge.
    pub primitive_two: SpinForm,
    /// Candidate form-degree one Rarita potential in the pinned normalization.
    pub gravitino_potential: SpinForm,
}

/// Given an actual ordered-D coefficient of D A_3, preserve the *spacetime*
/// Bianchi identity by splitting at the potential rather than after curling.
/// The two extra potential sectors are explicit, not assumed physical.
pub(crate) fn split_three_form_potential(input: &SpinForm) -> FourFormPotentialSplit {
    let primitive_three = band(input, 3, 0);
    let primitive_two = scale(act::<false>(&band(input, 3, 1), 3), rr(1, 7));
    let mut gravitino_potential = SpinForm::new();
    for j in 2..=3 {
        let part = act::<false>(&act::<false>(&band(input, 3, j), 3), 2);
        axpy(
            &mut gravitino_potential,
            &part,
            rr(-4, eigenvalue(3, j) * eigenvalue(2, j - 1)),
        );
    }
    FourFormPotentialSplit {
        primitive_three,
        primitive_two,
        gravitino_potential,
    }
}

pub(crate) fn split_lower_spinor_three_form_potential(input: &SpinForm) -> FourFormPotentialSplit {
    split_three_form_potential(&charge_transport(input, -1))
}

fn momentum_wedge(input: &SpinForm, k: usize, axis: usize) -> SpinForm {
    let from = form_layout(k);
    let to = form_layout(k + 1);
    let bit = 1_u16 << axis;
    input
        .iter()
        .filter_map(|(&i, z)| {
            let m = from.index_to_mask[i / S];
            if m & bit != 0 {
                return None;
            }
            let sign = if (m & (bit - 1)).count_ones() % 2 == 0 {
                1
            } else {
                -1
            };
            let j = to.mask_to_index[(m | bit) as usize].unwrap();
            Some((j * S + i % S, z.scaled(&r(sign))))
        })
        .collect()
}

#[test]
fn clifford_wedge_square_matches_every_frozen_descendant_column() {
    let a = cached_linearized_gravitino_curl_to_d_f_four_operator();
    assert_eq!(a.input_dimension, 1760);
    for j in 0..a.input_dimension {
        let input = SpinForm::from([(j, ExactQi::one())]);
        let twice = act::<true>(&act::<true>(&input, 2), 3);
        let new = to_descendant(&scale(twice, rr(-1, 4)));
        assert_eq!(
            a.apply_sparse(&input),
            new,
            "wrong frozen source column {j}"
        );
    }
    for degree in 1..=4 {
        for &j in &[
            0,
            1,
            13,
            177 % (S * form_layout(degree).index_to_mask.len()),
        ] {
            let input = SpinForm::from([(j, ExactQi::one())]);
            let mut result = act::<false>(&act::<true>(&input, degree), degree + 1);
            axpy(
                &mut result,
                &act::<true>(&act::<false>(&input, degree), degree - 1),
                r(-1),
            );
            assert_eq!(result, scale(input, r(V as i64 - 2 * degree as i64)));
        }
    }
}

#[test]
fn certified_candidate_requires_both_primitive_descendant_channels() {
    let Some(src) = std::env::var_os("ADYNKRA_FK_DESCENDANT_MISMATCH_JSON") else {
        return;
    };
    let raw = fs::read(src).unwrap();
    let stored: serde_json::Value = serde_json::from_slice(&raw).unwrap();
    assert_eq!(
        stored["schema"],
        "11d-certified-weight5-fourform-frozen-descendant-mismatch-v1"
    );
    let input: SpinForm = stored["scaled_descendant_coefficients"]
        .as_object()
        .unwrap()
        .iter()
        .map(|(i, v)| {
            (
                i.parse().unwrap(),
                ExactQi::from_integer(v.as_i64().unwrap()),
            )
        })
        .collect();
    let split = split_descendant(&input);
    let four = from_descendant(&split.primitive_four);
    assert!(!four.is_empty());
    assert!(!split.primitive_three.is_empty());
    assert!(act::<false>(&four, 4).is_empty());
    assert!(act::<false>(&split.primitive_three, 3).is_empty());
    assert_eq!(from_descendant(&split.quotient_representative), {
        let mut q = four.clone();
        axpy(&mut q, &act::<true>(&split.primitive_three, 3), r(1));
        q
    });

    let mut reconstructed = split.quotient_representative.clone();
    axpy(
        &mut reconstructed,
        &cached_linearized_gravitino_curl_to_d_f_four_operator()
            .apply_sparse(&split.projected_curl),
        r(1),
    );
    assert_eq!(input, reconstructed);

    let axis = stored["formal_momentum_axis"].as_u64().unwrap() as usize;
    assert!(momentum_wedge(&from_descendant(&input), 4, axis).is_empty());
    let pure_quotient_defect =
        momentum_wedge(&from_descendant(&split.quotient_representative), 4, axis);
    let curl_defect = momentum_wedge(&split.projected_curl, 2, axis);
    assert!(!pure_quotient_defect.is_empty());
    assert!(!curl_defect.is_empty());
    let emitted_defect = scale(act::<true>(&act::<true>(&curl_defect, 3), 4), rr(-1, 4));
    let mut closure = pure_quotient_defect.clone();
    axpy(&mut closure, &emitted_defect, r(1));
    assert!(closure.is_empty());

    let serialize = |x: &SpinForm| {
        x.iter()
            .map(|(&i, v)| {
                serde_json::json!([
                    i,
                    *v.real.numer(),
                    *v.real.denom(),
                    *v.imaginary.numer(),
                    *v.imaginary.denom()
                ])
            })
            .collect::<Vec<_>>()
    };
    let receipt = serde_json::json!({
        "schema":"11d-pinned-fourform-descendant-clifford-quotient-v1",
        "input_sha256":format!("{:x}",Sha256::digest(&raw)),
        "image_dimension":1760,"quotient_dimension":8800,
        "clifford_wedge_and_trace":"W=Gamma_a wedge, T=Gamma^a interior; A=-W^2/4",
        "degree_four_WT_bands":[0,5,12,21,32],
        "primitive_four_dimension":5280,"primitive_three_dimension":3520,
        "primitive_four_nonzero":four.len(),"primitive_three_nonzero":split.primitive_three.len(),
        "primitive_four_first_coordinate":serialize(&split.primitive_four).first().unwrap(),
        "primitive_three_first_coordinate":serialize(&split.primitive_three).first().unwrap(),
        "quotient_p_squared_D3_closure_residual":pure_quotient_defect.len(),
        "projected_curl_p_squared_D3_closure_residual":curl_defect.len(),
        "full_reconstructed_descendant_matches":true,
        "scope":"Pure-scale p_0 D^3 witness. Any algebraic Lorentz-invariant correction image containing its quotient has both irreducible primitive types. The pure quotient lift alone is not momentum-closed.",
    });
    eprintln!(
        "primitive four support {}, primitive three support {}, closure defects {}/{}",
        four.len(),
        split.primitive_three.len(),
        pure_quotient_defect.len(),
        curl_defect.len()
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_DESCENDANT_QUOTIENT_RECEIPT") {
        fs::write(out, serde_json::to_vec_pretty(&receipt).unwrap()).unwrap();
    }
}

#[cfg(test)]
fn scalar_d_a3_at_triple(triple: [usize; 3]) -> SpinForm {
    assert!(triple[0] > triple[1] && triple[1] > triple[2]);
    let n = form_layout(3).index_to_mask.len();
    let charge = real_charge();
    let mut out = SpinForm::new();
    for j in 0..n {
        let mask = form_layout(3).index_to_mask[j];
        let cell = |to: usize, from: usize| {
            let mut s = (0..S).find(|&r| charge[r][from] != 0).unwrap();
            let mut sign = i64::from(charge[s][from]);
            for a in (0..V).rev().filter(|&a| mask & (1 << a) != 0) {
                let (next, v) = gamma_columns()[a][s];
                s = next;
                sign *= v * lorentz_sign(a);
            }
            if s == to { sign } else { 0 }
        };
        for (i, &outer) in triple.iter().enumerate() {
            let rest = triple
                .into_iter()
                .filter(|&a| a != outer)
                .collect::<Vec<_>>();
            let x =
                (cell(rest[0], rest[1]) - cell(rest[1], rest[0])) * (if i == 1 { -1 } else { 1 });
            if x != 0 {
                out.insert(j * S + outer, ExactQi::from_integer(x));
            }
        }
    }
    out
}

#[test]
fn closed_descendant_has_a_local_potential_lift_with_explicit_auxiliaries() {
    let Some(src) = std::env::var_os("ADYNKRA_FK_DESCENDANT_MISMATCH_JSON") else {
        return;
    };
    let raw = fs::read(src).unwrap();
    let stored: serde_json::Value = serde_json::from_slice(&raw).unwrap();
    let triple =
        serde_json::from_value::<[usize; 3]>(stored["exterior_spinor_triple"].clone()).unwrap();
    let dp = scalar_d_a3_at_triple(triple);
    let trial = split_three_form_potential(&dp);
    assert!(!trial.primitive_three.is_empty());
    assert!(!trial.primitive_two.is_empty());
    assert!(!trial.gravitino_potential.is_empty());
    assert!(act::<false>(&trial.primitive_three, 3).is_empty());
    assert!(act::<false>(&trial.primitive_two, 2).is_empty());
    let mut aux = trial.primitive_three.clone();
    axpy(&mut aux, &act::<true>(&trial.primitive_two, 2), r(1));
    let mut recomposed = aux.clone();
    axpy(
        &mut recomposed,
        &act::<true>(&act::<true>(&trial.gravitino_potential, 1), 2),
        rr(-1, 4),
    );
    assert_eq!(dp, recomposed, "potential split did not reconstruct D A3");
    let remembered = stored["scaled_descendant_coefficients"]
        .as_object()
        .unwrap()
        .iter()
        .map(|(i, v)| {
            (
                i.parse().unwrap(),
                ExactQi::from_integer(v.as_i64().unwrap()),
            )
        })
        .collect::<SpinForm>();
    let mut rows = Vec::new();
    for axis in 0..V {
        let direct = to_descendant(&momentum_wedge(&dp, 3, axis));
        if axis == 0 {
            assert_eq!(remembered, direct, "independent p0 D3 witness changed");
        }
        let curl = momentum_wedge(&trial.gravitino_potential, 1, axis);
        let lift = momentum_wedge(&aux, 3, axis);
        let mut rebuilt = to_descendant(&lift);
        axpy(
            &mut rebuilt,
            &cached_linearized_gravitino_curl_to_d_f_four_operator().apply_sparse(&curl),
            r(1),
        );
        assert_eq!(
            direct, rebuilt,
            "descendant composition mismatch on formal momentum axis {axis}"
        );
        assert!(momentum_wedge(&curl, 2, axis).is_empty());
        assert!(momentum_wedge(&lift, 4, axis).is_empty());
        let projected = split_descendant(&direct);
        assert_eq!(
            split_descendant(&to_descendant(&lift)).quotient_representative,
            projected.quotient_representative
        );
        rows.push((axis, direct.len(), curl.len(), lift.len()));
        // Check the mixed closure coefficients as well.  Every square and
        // every cross coefficient of p wedge p wedge is tested, not just
        // values on coordinate axes.
        for previous in 0..axis {
            let mut cross = momentum_wedge(&curl, 2, previous);
            axpy(
                &mut cross,
                &momentum_wedge(
                    &momentum_wedge(&trial.gravitino_potential, 1, previous),
                    2,
                    axis,
                ),
                r(1),
            );
            assert!(cross.is_empty());
            let mut cross = momentum_wedge(&lift, 4, previous);
            axpy(
                &mut cross,
                &momentum_wedge(&momentum_wedge(&aux, 3, previous), 4, axis),
                r(1),
            );
            assert!(cross.is_empty());
        }
    }
    let serialize = |input: &SpinForm| {
        input
            .iter()
            .map(|(&i, v)| {
                serde_json::json!([
                    i,
                    *v.real.numer(),
                    *v.real.denom(),
                    *v.imaginary.numer(),
                    *v.imaginary.denom()
                ])
            })
            .collect::<Vec<_>>()
    };
    let receipt = serde_json::json!({
        "schema":"11d-potential-level-closed-descendant-extension-v1",
        "source_sha256":format!("{:x}",Sha256::digest(&raw)),
        "component":"scalar-source exterior D16 D1 D0 coefficient",
        "formal_momentum_axes":V,"mixed_momentum_coefficients_per_bianchi_check":55,
        "potential_auxiliary_types":{"primitive_spinor_three_form":3520,"primitive_spinor_two_form":1408},
        "pointwise_nonzero_momentum_closed_quotient_dimension":3520,
        "potential_dimension":3520+1408,
        "curl_is_spacetime_exact":true,"auxiliary_term_is_spacetime_exact":true,
        "rows_axis_descendant_curl_aux":rows,
        "gravitino_potential":serialize(&trial.gravitino_potential),
        "primitive_auxiliary_three":serialize(&trial.primitive_three),
        "primitive_auxiliary_two":serialize(&trial.primitive_two),
        "scope":"Constructive closure-preserving split of this coefficient in an enlarged descendant relation; gauge descent and physical normalization of the resulting gravitino are not established.",
    });
    eprintln!(
        "potential split: D A3 {}, gravitino {}, auxiliary three {}, auxiliary two {} nonzero coefficients; all p decompositions and mixed Bianchi verified",
        dp.len(),
        trial.gravitino_potential.len(),
        trial.primitive_three.len(),
        trial.primitive_two.len()
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_DESCENDANT_POTENTIAL_SPLIT_RECEIPT") {
        fs::write(out, serde_json::to_vec_pretty(&receipt).unwrap()).unwrap();
    }
}

#[path = "fourform_descendant_gauge_probe.rs"]
#[cfg(test)]
mod gauge_probe;

#[cfg(test)]
#[path = "dual_typed_fourform_descendant_rank.rs"]
mod dual_typed_rank;

#[cfg(test)]
#[path = "dual_typed_superfield_boundary.rs"]
mod superfield_boundary;

#[cfg(test)]
#[path = "dual_typed_threeform_gauge_extension.rs"]
mod threeform_gauge_extension;

#[cfg(test)]
#[path = "dual_typed_gravitino_gauge_extension.rs"]
mod gravitino_gauge_extension;

#[cfg(test)]
#[path = "physical_fk_descendant_prolongation.rs"]
mod unchanged_descendant_prolongation;

#[path = "physical_fk_trace_compensated_map.rs"]
pub(crate) mod trace_compensated_map;
