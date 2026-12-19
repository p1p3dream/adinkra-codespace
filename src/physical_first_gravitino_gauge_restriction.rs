//! Leading gravitino-curl restriction to the complete first gauge kernel
//! of the frozen Riemann and X2/X5 equations.
use super::*;
use num_rational::Ratio;

type Slices = Vec<BTreeMap<usize, ExactQi>>;

fn add(map: &mut BTreeMap<usize, ExactQi>, coordinate: usize, coefficient: &ExactQi) {
    let entry = map.entry(coordinate).or_insert_with(ExactQi::zero);
    entry.add_assign(coefficient);
    if entry.is_zero() {
        map.remove(&coordinate);
    }
}

fn load_lifts(path: impl AsRef<Path>) -> (String, Vec<Slices>) {
    let bytes = std::fs::read(path).unwrap();
    let report: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
    assert_eq!(
        report["schema"],
        "11d-first-local-literal-hook-sample-rational-kernel-v1"
    );
    let declared = report["kernel_vectors_in_declared_registers"]
        .as_array()
        .unwrap();
    assert_eq!(declared.len(), V);
    let canonical = canonical_gamma_traceless_frame_basis();
    let lifts = declared
        .iter()
        .enumerate()
        .map(|(lane, candidate)| {
            let mut h = vec![BTreeMap::new(); S];
            let mut gradients = Vec::new();
            let mut scale = Vec::new();
            for entry in candidate.as_array().unwrap() {
                let index = entry[0].as_u64().unwrap() as usize;
                let n = entry[1].as_str().unwrap().parse().unwrap();
                let d = entry[2].as_str().unwrap().parse().unwrap();
                if index < H {
                    for (&raw, factor) in &canonical[index / S] {
                        add(&mut h[index % S], raw, &factor.scaled(&Ratio::new(n, d)));
                    }
                } else if index < H + MONOMIALS {
                    // The actual eleven lifts have only momentum in the
                    // scale slot. Thus D Psi cannot contribute to D^3.
                    assert!(index >= H + WEDGE);
                    scale.push((index - H - WEDGE, Ratio::<i64>::new(n, d)));
                } else {
                    gradients.push((index - H - MONOMIALS, Ratio::<i64>::new(n, d)));
                }
            }
            assert_eq!(scale, vec![(lane, Ratio::new(-1, 9))]);
            assert_eq!(gradients, vec![(lane, Ratio::from_integer(1))]);
            h
        })
        .collect();
    (format!("{:x}", Sha256::digest(bytes)), lifts)
}

fn mask_ordinal(mask: u16) -> usize {
    // form basis is increasing numeric mask order, not lexicographic
    (0..mask)
        .filter(|m| m.count_ones() == mask.count_ones())
        .count()
}

fn psi_to_d_delta(
    degree: usize,
    outer: usize,
    form_dimension: usize,
    form: &BTreeMap<u16, ExactQi>,
    destination: &mut BTreeMap<usize, ExactQi>,
) {
    let prolongation = form
        .iter()
        .map(|(&mask, coefficient)| {
            let ordinal = mask_ordinal(mask);
            assert!(ordinal < form_dimension);
            (outer * form_dimension + ordinal, coefficient.clone())
        })
        .collect();
    for (coord, value) in physical::inject_d_holonomy_form_into_d_delta(degree, &prolongation) {
        add(destination, coord, &value);
    }
}

fn leading_d_delta(triple: [usize; 3], raw_h: &Slices) -> BTreeMap<usize, ExactQi> {
    assert!(triple[0] > triple[1] && triple[1] > triple[2]);
    let mut d_delta = BTreeMap::new();
    for (r, &outer) in triple.iter().enumerate() {
        let rest = triple
            .iter()
            .copied()
            .filter(|&a| a != outer)
            .collect::<Vec<_>>();
        let mut dh = BTreeMap::new();
        for (inner, at, sign) in [(rest[0], rest[1], 1), (rest[1], rest[0], -1)] {
            for (&raw, coeff) in &raw_h[at] {
                let x = coeff.scaled(&Ratio::from_integer(if r == 1 { -sign } else { sign }));
                add(&mut dh, inner * S * V + raw, &x);
            }
        }
        let psi = physical::solve_conventional_compensators(&dh);
        for (degree, dimension, form) in [
            (1, 11, &psi.psi_one),
            (3, 165, &psi.psi_three),
            (4, 330, &psi.psi_four),
            (5, 462, &psi.psi_five),
        ] {
            psi_to_d_delta(degree, outer, dimension, form, &mut d_delta);
        }
    }
    d_delta
}

fn lcm(a: i64, b: i64) -> i64 {
    let (mut x, mut y) = (a, b);
    while y != 0 {
        (x, y) = (y, x % y);
    }
    (a / x).checked_mul(b).unwrap()
}

type Gaussian = [i64; 2];

fn mul([a, b]: Gaussian, [c, d]: Gaussian, p: i64) -> Gaussian {
    [(a * c - b * d).rem_euclid(p), (a * d + b * c).rem_euclid(p)]
}

fn inverse([a, b]: Gaussian, p: i64) -> Gaussian {
    let mut x = (a * a + b * b).rem_euclid(p);
    assert_ne!(x, 0);
    let mut y = 1;
    let mut e = p - 2;
    while e > 0 {
        if e % 2 == 1 {
            y = y * x % p;
        }
        e /= 2;
        x = x * x % p;
    }
    [a * y % p, (-b * y).rem_euclid(p)]
}

#[test]
fn first_local_gravitino_frozen_curl_rejects_metric_lifts() {
    let Some(input) = std::env::var_os("ADYNKRA_FK_FIRST_HOOK_LIFT_JSON") else {
        return;
    };
    let (input_sha, lifts) = load_lifts(input);
    let mut pivots: [Option<[Gaussian; V]>; V] = [None; V];
    let mut witnesses = Vec::new();
    let mut triples_checked = 0;
    let mut compared = 0;
    const PRIME: i64 = 1073741783;
    for triple in [
        [23, 3, 0],
        [16, 1, 0],
        [17, 16, 0],
        [31, 16, 0],
        [24, 13, 2],
        [29, 18, 4],
    ] {
        let mut rows = BTreeMap::<(usize, usize), BTreeMap<usize, ExactQi>>::new();
        for (lane, raw_h) in lifts.iter().enumerate() {
            let d_delta = leading_d_delta(triple, raw_h);
            let input = physical::Eq25FermionicFrameInput {
                d_delta,
                d_scale: BTreeMap::new(),
            };
            let frame = physical::apply_eq25_fermionic_frame(&input).unwrap();
            for axis in [0, 1, 3] {
                let mut composed = BTreeMap::new();
                for (&column, value) in &frame {
                    for (target_row, coeff) in &rarita_curvature_columns()[column] {
                        if coeff.monomial != MomentumMonomial::variable(axis) {
                            continue;
                        }
                        add(
                            &mut composed,
                            *target_row,
                            &multiply_exact_qi_by_public(value, coeff),
                        );
                    }
                }
                let printed = physical::apply_eq29_fermionic_anholonomy(&input, axis).unwrap();
                assert_eq!(printed, composed);
                compared += physical::VECTOR_DIMENSION * (physical::VECTOR_DIMENSION - 1) / 2 * S;
                for (r, delta) in composed {
                    if !delta.is_zero() {
                        rows.entry((axis, r)).or_default().insert(lane, delta);
                    }
                }
            }
        }
        triples_checked += 1;
        for ((axis, row), values) in rows {
            let scale = values
                .values()
                .flat_map(|v| [*v.real.denom(), *v.imaginary.denom()])
                .fold(1, lcm);
            let integral = values
                .into_iter()
                .map(|(i, v)| {
                    (
                        i,
                        [v.real, v.imaginary]
                            .map(|x| x.numer().checked_mul(scale / x.denom()).unwrap()),
                    )
                })
                .collect::<BTreeMap<_, _>>();
            let mut vector: [Gaussian; V] = std::array::from_fn(|i| {
                integral
                    .get(&i)
                    .copied()
                    .unwrap_or_default()
                    .map(|x| x.rem_euclid(PRIME))
            });
            for j in 0..V {
                let f = vector[j];
                if f == [0, 0] {
                    continue;
                }
                if let Some(prior) = &pivots[j] {
                    for k in j..V {
                        let sub = mul(prior[k], f, PRIME);
                        vector[k] =
                            std::array::from_fn(|a| (vector[k][a] - sub[a]).rem_euclid(PRIME));
                    }
                } else {
                    let inv = inverse(f, PRIME);
                    for x in &mut vector[j..] {
                        *x = mul(*x, inv, PRIME);
                    }
                    pivots[j] = Some(vector);
                    witnesses.push(serde_json::json!({"descending_D_triple":triple,
                       "momentum_axis":axis,"target_curl_row":row,"denominator":scale,
                       "gaussian_integer_numerators_by_gauge_lift":integral}));
                    break;
                }
            }
            if witnesses.len() == V {
                break;
            }
        }
        if witnesses.len() == V {
            break;
        }
    }
    eprintln!(
        "frozen Eq. (25) p D^3 curl: tested {triples_checked} triples, Eq29 parity {compared} cells, rank {}",
        witnesses.len()
    );
    assert_eq!(witnesses.len(), V);
    if let Some(path) = std::env::var_os("ADYNKRA_FK_FIRST_GRAVITINO_RECEIPT") {
        let proof = serde_json::json!({
            "schema":"11d-first-local-frozen-eq25-gravitino-exclusion-v1",
            "scope":"Frozen canonical lower-spinor H320 + Psi section with independent Lorentz two-form set to zero",
            "gauge_lifts_sha256":input_sha,"columns":V,"rank":witnesses.len(),"prime":PRIME,
            "explicit_triples_evaluated":triples_checked,
            "eq25_target_curl_vs_eq29_entries":compared,"selected_rows":witnesses,
        });
        std::fs::write(path, serde_json::to_vec_pretty(&proof).unwrap()).unwrap();
    }
}

#[test]
fn certified_weight_five_fourform_scalar_cannot_match_frozen_descendant() {
    let Some(out) = std::env::var_os("ADYNKRA_FK_WEIGHT5_CERTIFIED_IMAGE_RECEIPT") else {
        return;
    };
    use crate::eleven_dimensional_majorana::{real_charge_conjugation, real_gamma_matrices};
    let gamma = real_gamma_matrices();
    let charge = real_charge_conjugation();
    let mut words: Vec<Vec<(usize, i64)>> = gamma
        .iter()
        .chain(std::iter::once(&charge))
        .map(|matrix| {
            (0..S)
                .map(|j| {
                    let values = (0..S)
                        .filter(|&i| matrix[i][j] != 0)
                        .map(|i| (i, i64::from(matrix[i][j])))
                        .collect::<Vec<_>>();
                    assert_eq!(values.len(), 1);
                    values[0]
                })
                .collect()
        })
        .collect();
    let charge = words.pop().unwrap();
    // Scalar-only control H=0. The surviving four-form has a nonzero
    // coefficient of q wedge (Gamma_[abc] C) D D Psi. Strip that nonzero
    // common phase and scale, which cannot change the image test.
    let triple = [16, 1, 0];
    let mask = triple.iter().fold(0, |m, &j| m | (1_u32 << j));
    let mut slices = BTreeMap::new();
    for a in 1..V {
        for b in a + 1..V {
            for c in b + 1..V {
                let entry = target_four_form_lexicographic_ordinal([0, a, b, c]);
                let gamma_cell = |i: usize, j: usize| -> i64 {
                    let (mut k, mut s) = charge[j];
                    for u in [c, b, a] {
                        let (next, val) = words[u][k];
                        k = next;
                        s *= val;
                    }
                    if k == i { s } else { 0 }
                };
                for &outer in &triple {
                    let rest = triple
                        .iter()
                        .copied()
                        .filter(|&j| j != outer)
                        .collect::<Vec<_>>();
                    let coefficient = gamma_cell(rest[0], rest[1]) - gamma_cell(rest[1], rest[0]);
                    if coefficient == 0 {
                        continue;
                    }
                    let outer_d = left_multiply_d(
                        rest[1],
                        &CanonicalSuperPolynomial::scalar(ExactQi::from_integer(coefficient)),
                    )
                    .unwrap();
                    let inner_d = left_multiply_d(rest[0], &outer_d).unwrap();
                    let differentiated = left_multiply_d(outer, &inner_d).unwrap();
                    for (m, z) in differentiated.terms {
                        if m.exterior_spinor_mask == mask {
                            assert!(m.momentum.exponents.iter().all(|&p| p == 0));
                            // This coefficient has one external p_0 from
                            // the target exterior derivative. The chosen
                            // three-form has no 0 index.
                            add(
                                &mut slices,
                                outer * physical::W_FOUR_FORM_DIMENSION + entry,
                                &z,
                            );
                        }
                    }
                }
            }
        }
    }
    assert!(!slices.is_empty());
    let expected = physical::recover_gravitino_curl_from_linearized_d_f_four(&slices);
    let error = expected.expect_err("scalar-only descendant unexpectedly lies in frozen image");
    assert!(error.contains("outside the exact gravitino-curl image"));
    let support = slices
        .iter()
        .map(|(&i, v)| {
            assert_eq!(*v.imaginary.numer(), 0);
            assert_eq!(*v.real.denom(), 1);
            (i, *v.real.numer())
        })
        .collect::<BTreeMap<usize, i64>>();
    let lift = std::env::var_os("ADYNKRA_FK_WEIGHT5_CERTIFIED_SOURCE_RECEIPT").unwrap();
    let verified = std::fs::read(lift).unwrap();
    let receipt: serde_json::Value = serde_json::from_slice(&verified).unwrap();
    assert_eq!(
        receipt["joint_fourform_potential_kernel"][1],
        serde_json::json!([66, -77, -11, 0, 0, 0, -352, 864])
    );
    let proof = serde_json::json!({
        "schema":"11d-certified-weight5-fourform-frozen-descendant-mismatch-v1",
        "candidate_receipt_sha256":format!("{:x}",Sha256::digest(&verified)),
        "input":"H=0 independent scale basis; stripped common nonzero scalar phase and normalization",
        "formal_momentum_axis":0,"exterior_spinor_triple":triple,
        "descendant_register_dimension":S*physical::W_FOUR_FORM_DIMENSION,
        "source_descendant_nonzeros":slices.len(),
        "scaled_descendant_coefficients":support,
        "result":error,
        "scope":"Excludes this candidate from the pinned linearized D F to gravitino-curl image relation as an off-shell polynomial identity. No conclusion after adding off-shell torsion terms or changing the descendant relation.",
    });
    std::fs::write(out, serde_json::to_vec_pretty(&proof).unwrap()).unwrap();
    eprintln!("{error}; {} input entries", slices.len());
}
