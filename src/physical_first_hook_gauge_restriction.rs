//! Export literal Eq. (40) coefficient rows on the exact first Riemann gauge
//! basis. Sampling provides rank lower bounds; it does not prove gauge descent
//! of any vector surviving the sample. The selected rows and raw operands are
//! serialized so the device result can be checked independently.

use super::*;
use num_rational::Ratio;
use std::io::Write;

type Triplet = [i32; 4];
type Pbws = Vec<Vec<(usize, usize, i32)>>;

fn literal_pbw_rows() -> Pbws {
    let mut pbw = vec![vec![]; MONOMIALS];
    let unit = CanonicalSuperPolynomial::scalar(ExactQi::one());
    for c in 0..S {
        let inner = left_multiply_d(c, &unit).unwrap();
        for d in 0..S {
            for (m, x) in left_multiply_d(d, &inner).unwrap().terms {
                let j = id_monomial(&m);
                let x = if j < WEDGE {
                    assert_eq!(*x.imaginary.numer(), 0);
                    x.real
                } else {
                    assert_eq!(*x.real.numer(), 0);
                    x.imaginary
                } * 2;
                assert_eq!(*x.denom(), 1);
                pbw[j].push((d, c, i32::try_from(*x.numer()).unwrap()));
            }
        }
    }
    assert!(pbw[..WEDGE].iter().all(|v| v.len() == 2));
    assert!(pbw[WEDGE..].iter().all(|v| !v.is_empty()));
    pbw
}

fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn row_dictionary(degree: usize) -> (usize, i64, Vec<Vec<(usize, i32)>>) {
    row_dictionary_for_basis(degree, &canonical_gamma_traceless_frame_basis())
}

fn row_dictionary_for_basis(
    degree: usize,
    basis: &[BTreeMap<usize, ExactQi>],
) -> (usize, i64, Vec<Vec<(usize, i32)>>) {
    let gamma = physical::gamma_dh_operator(degree);
    let projector = physical::hook_projector_operator(degree);
    let scale = projector
        .columns
        .iter()
        .flatten()
        .map(|e| *e.coefficient.real.denom())
        .fold(1, |a, b| a * (b / gcd(a, b)));
    let mut columns = vec![BTreeMap::<usize, i32>::new(); projector.output_dimension * S];
    for (h, v) in basis.iter().enumerate() {
        for d in 0..S {
            for (&raw, weight) in v {
                assert_eq!(*weight.imaginary.numer(), 0);
                let index = d * S * V + raw;
                for first in &gamma.columns[index] {
                    assert_eq!(*first.coefficient.imaginary.numer(), 0);
                    let leading = weight.real * first.coefficient.real * scale;
                    for second in &projector.columns[first.row] {
                        assert_eq!(*second.coefficient.imaginary.numer(), 0);
                        let x = leading * second.coefficient.real;
                        assert_eq!(*x.denom(), 1);
                        *columns[second.row * S + d].entry(h).or_default() +=
                            i32::try_from(*x.numer()).unwrap();
                    }
                }
            }
        }
    }
    (
        projector.output_dimension,
        scale,
        columns
            .into_iter()
            .map(|m| m.into_iter().filter(|&(_, v)| v != 0).collect())
            .collect(),
    )
}

fn coefficient_row(
    dictionary: &[Vec<(usize, i32)>],
    pbw: &Pbws,
    row: usize,
    monomial: usize,
) -> Vec<(usize, i32)> {
    let mut terms = BTreeMap::new();
    for &(d, c, sign) in &pbw[monomial] {
        for &(h, contraction) in &dictionary[row * S + d] {
            *terms.entry(h * S + c).or_default() += contraction * sign;
        }
    }
    terms.into_iter().filter(|&(_, v)| v != 0).collect()
}

fn compare_literal_row(
    degree: usize,
    scale: i64,
    row: usize,
    monomial: usize,
    pbw: &Pbws,
    terms: &[(usize, i32)],
    lane: &[Triplet],
    basis: &[BTreeMap<usize, ExactQi>],
) {
    let mut source = BTreeMap::<usize, Vec<(usize, Ratio<i64>)>>::new();
    for &[col, _, num, den] in lane {
        source
            .entry(col as usize % S)
            .or_default()
            .push((col as usize / S, Ratio::new(i64::from(num), i64::from(den))));
    }
    let mut jet: BTreeMap<usize, ExactQi> = BTreeMap::new();
    for &(d, c, factor) in &pbw[monomial] {
        for &(h, v) in source.get(&c).into_iter().flatten() {
            for (&raw, weight) in &basis[h] {
                let value = weight.scaled(&(v * Ratio::new(i64::from(factor), 2)));
                jet.entry(d * S * V + raw)
                    .or_insert_with(ExactQi::zero)
                    .add_assign(&if monomial < WEDGE {
                        value
                    } else {
                        value.times_i()
                    });
            }
        }
    }
    let actual = physical::apply_leading_physical_x(&jet);
    let exact = if degree == 2 {
        actual.x_two_11000
    } else {
        actual.x_five_10002
    };
    let value = exact.get(&row).cloned().unwrap_or_else(ExactQi::zero);
    let value = if (monomial < WEDGE) == (degree == 2) {
        assert_eq!(*value.imaginary.numer(), 0);
        value.real * if degree == 5 { -1 } else { 1 }
    } else {
        assert_eq!(*value.real.numer(), 0);
        value.imaginary
    } * (32 * scale);
    let predicted = terms
        .iter()
        .filter_map(|&(src, q)| {
            source
                .get(&(src % S))?
                .iter()
                .find_map(|&(h, v)| (h == src / S).then_some(v * i64::from(q)))
        })
        .sum::<Ratio<i64>>();
    assert_eq!(predicted, value, "degree {degree} row {row} PBW {monomial}");
}

fn next(state: &mut u64, size: usize) -> usize {
    *state ^= *state >> 12;
    *state ^= *state << 25;
    *state ^= *state >> 27;
    (state.wrapping_mul(0x2545F4914F6CDD1D) % size as u64) as usize
}

fn sample(
    rows: usize,
    degree: usize,
    principal: usize,
    momentum: usize,
) -> BTreeSet<(usize, usize)> {
    let mut state = 0xd1b54a32d192ed03 ^ degree as u64;
    let mut chosen = BTreeSet::new();
    while chosen.len() < principal {
        chosen.insert((next(&mut state, rows), next(&mut state, WEDGE)));
    }
    while chosen.len() < principal + momentum {
        chosen.insert((next(&mut state, rows), WEDGE + next(&mut state, V)));
    }
    chosen
}

#[test]
fn first_local_riemann_basis_literal_hook_rows_for_device() {
    let Some(out) = std::env::var_os("ADYNKRA_FK_FIRST_HOOK_ROWS") else {
        return;
    };
    export_hook_rows(
        false,
        out,
        std::env::var_os("ADYNKRA_FK_FIRST_GAUGE_KERNEL_JSON").unwrap(),
    );
}

#[test]
fn first_local_dual_typed_hook_rows_for_device() {
    let Some(out) = std::env::var_os("ADYNKRA_FK_DUAL_FIRST_HOOK_ROWS") else {
        return;
    };
    export_hook_rows(
        true,
        out,
        std::env::var_os("ADYNKRA_FK_DUAL_FIRST_GAUGE_KERNEL_JSON").unwrap(),
    );
}

fn export_hook_rows(dual: bool, out: std::ffi::OsString, input: std::ffi::OsString) {
    let out = PathBuf::from(out);
    let raw = std::fs::read(input).unwrap();
    let expected: serde_json::Value = serde_json::from_slice(&raw).unwrap();
    assert_eq!(
        expected["schema"],
        if dual {
            "11d-dual-typed-riemann-leading-local-kernel-v1"
        } else {
            "11d-source-fixed-riemann-leading-local-kernel-v1"
        }
    );
    let lifts = expected["free_unit_kernel_basis_num_den"]
        .as_array()
        .unwrap();
    let lanes = lifts.len();
    assert!((1..=1024).contains(&lanes));
    assert_eq!(
        expected["column_layout"]["h_derivative"],
        serde_json::json!([0, H])
    );
    let lifts = lifts
        .iter()
        .enumerate()
        .map(|(lane, v)| {
            v.as_array()
                .unwrap()
                .iter()
                .filter_map(|value| {
                    let c = value[0].as_u64().unwrap() as usize;
                    (c < H).then(|| {
                        [
                            i32::try_from(c).unwrap(),
                            i32::try_from(lane).unwrap(),
                            value[1].as_str().unwrap().parse::<i32>().unwrap(),
                            value[2].as_str().unwrap().parse::<i32>().unwrap(),
                        ]
                    })
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let pbw = literal_pbw_rows();
    let basis = if dual {
        dual_typed_h_basis()
    } else {
        canonical_gamma_traceless_frame_basis()
    };
    let mut terms = Vec::new();
    let mut offsets = vec![0];
    let mut row_labels = Vec::new();
    let mut controls = [0, 0];
    for degree in [2, 5] {
        let (row_count, scale, dictionary) = row_dictionary_for_basis(degree, &basis);
        for (row, monomial) in sample(row_count, degree, 4096, 1024) {
            let coefficients = coefficient_row(&dictionary, &pbw, row, monomial);
            let band = usize::from(monomial >= WEDGE);
            if controls[band] < degree * 2 && !coefficients.is_empty() {
                for candidate in [
                    0,
                    11.min(lanes - 1),
                    74.min(lanes - 1),
                    287.min(lanes - 1),
                    lanes - 1,
                ] {
                    compare_literal_row(
                        degree,
                        scale,
                        row,
                        monomial,
                        &pbw,
                        &coefficients,
                        &lifts[candidate],
                        &basis,
                    );
                }
                controls[band] += 1;
            }
            terms.extend(coefficients);
            offsets.push(terms.len() as u32);
            row_labels.push([degree, row, monomial, scale as usize]);
        }
    }
    assert_eq!(controls, [10, 10]);
    let basis_terms = lifts.iter().map(Vec::len).sum::<usize>();
    let mut output = BufWriter::new(File::create(&out).unwrap());
    output.write_all(b"FKGRD201").unwrap();
    for count in [H, lanes, row_labels.len(), terms.len(), basis_terms] {
        output
            .write_all(&u32::try_from(count).unwrap().to_le_bytes())
            .unwrap();
    }
    for x in offsets {
        output.write_all(&x.to_le_bytes()).unwrap();
    }
    for (source, value) in &terms {
        output
            .write_all(&u32::try_from(*source).unwrap().to_le_bytes())
            .unwrap();
        output.write_all(&value.to_le_bytes()).unwrap();
    }
    for x in lifts.iter().flatten().flatten() {
        output.write_all(&x.to_le_bytes()).unwrap();
    }
    output.flush().unwrap();
    let report = serde_json::json!({
        "schema":if dual {"11d-dual-typed-riemann-leading-hook-row-sample-v1"} else {"11d-source-fixed-riemann-leading-hook-row-sample-v1"},
        "input_sha256":format!("{:x}",Sha256::digest(&raw)),
        "source_registers":H,"riemann_basis_dimension":lanes,
        "sampled_row_count":row_labels.len(),"csr_nonzeros":terms.len(),
        "basis_nonzeros":basis_terms,"independent_literal_controls_by_band_and_five_lanes":controls,
        "convention":if dual {"Eq. (40) lower-frame hooks on the covariantly dual-typed H source basis"} else {"Eq. (40) frozen lower-frame hooks on the original Eq. (25) Riemann basis; x2 real and x5 imaginary scalar factors stripped, with momentum phase stripped separately"},
        "rows_degree_flat_row_pbw_ord_projector_denominator":row_labels,
    });
    std::fs::write(
        out.with_extension("json"),
        serde_json::to_vec_pretty(&report).unwrap(),
    )
    .unwrap();
}

#[test]
fn first_local_hook_eleven_lifts_export_all_projection_rows() {
    let Some(path) = std::env::var_os("ADYNKRA_FK_FIRST_HOOK_FULL_ROWS") else {
        return;
    };
    export_full_hook_rows(
        false,
        path,
        std::env::var_os("ADYNKRA_FK_FIRST_HOOK_LIFT_JSON").unwrap(),
    );
}

#[test]
fn first_local_dual_typed_eleven_lifts_export_all_projection_rows() {
    let Some(path) = std::env::var_os("ADYNKRA_FK_DUAL_FIRST_HOOK_FULL_ROWS") else {
        return;
    };
    export_full_hook_rows(
        true,
        path,
        std::env::var_os("ADYNKRA_FK_DUAL_FIRST_HOOK_LIFT_JSON").unwrap(),
    );
}

fn export_full_hook_rows(dual: bool, path: std::ffi::OsString, input: std::ffi::OsString) {
    let path = PathBuf::from(path);
    let raw = std::fs::read(input).unwrap();
    let witness: serde_json::Value = serde_json::from_slice(&raw).unwrap();
    assert_eq!(
        witness["schema"],
        "11d-first-local-literal-hook-sample-rational-kernel-v1"
    );
    let exact = witness["kernel_vectors_in_declared_registers"]
        .as_array()
        .unwrap();
    assert_eq!(exact.len(), V);
    let basis_scale = if dual { 11 } else { 9 };
    let mut lift = vec![0i32; H * V];
    for (v, vector) in exact.iter().enumerate() {
        let mut source = BTreeMap::new();
        for value in vector.as_array().unwrap() {
            let x = value[0].as_u64().unwrap() as usize;
            let n = value[1].as_str().unwrap().parse::<i64>().unwrap();
            let d = value[2].as_str().unwrap().parse::<i64>().unwrap();
            assert!(source.insert(x, Ratio::new(n, d)).is_none());
            if x < H {
                assert_eq!(basis_scale % d, 0);
                lift[x * V + v] = i32::try_from(n * (basis_scale / d)).unwrap();
            }
        }
        for j in 0..V {
            assert_eq!(
                source
                    .get(&(H + MONOMIALS + j))
                    .copied()
                    .unwrap_or_default(),
                Ratio::from_integer(i64::from(v == j))
            );
        }
        if dual {
            check_dual_metric_gauge_lift(v, &source);
        }
    }
    let (nx, dx, mut dictionary) = if dual {
        row_dictionary_for_basis(2, &dual_typed_h_basis())
    } else {
        row_dictionary(2)
    };
    let (ny, dy, second) = if dual {
        row_dictionary_for_basis(5, &dual_typed_h_basis())
    } else {
        row_dictionary(5)
    };
    dictionary.extend(second);
    let pbw = literal_pbw_rows();
    let nterms = dictionary.iter().map(Vec::len).sum::<usize>();
    let npbw = pbw.iter().map(Vec::len).sum::<usize>();
    let mut file = BufWriter::new(File::create(&path).unwrap());
    file.write_all(b"FKGRDV01").unwrap();
    for x in [nx, ny, V, S, H / S, MONOMIALS, nterms, npbw] {
        file.write_all(&u32::try_from(x).unwrap().to_le_bytes())
            .unwrap();
    }
    let mut cursor = 0_u32;
    file.write_all(&cursor.to_le_bytes()).unwrap();
    for row in &dictionary {
        cursor += row.len() as u32;
        file.write_all(&cursor.to_le_bytes()).unwrap();
    }
    for &(h, factor) in dictionary.iter().flatten() {
        file.write_all(&i32::try_from(h).unwrap().to_le_bytes())
            .unwrap();
        file.write_all(&factor.to_le_bytes()).unwrap();
    }
    let mut cursor = 0_u32;
    file.write_all(&cursor.to_le_bytes()).unwrap();
    for row in &pbw {
        cursor += row.len() as u32;
        file.write_all(&cursor.to_le_bytes()).unwrap();
    }
    for &(d, c, factor) in pbw.iter().flatten() {
        for x in [i32::try_from(d).unwrap(), i32::try_from(c).unwrap(), factor] {
            file.write_all(&x.to_le_bytes()).unwrap();
        }
    }
    for x in lift {
        file.write_all(&x.to_le_bytes()).unwrap();
    }
    file.flush().unwrap();
    let report = serde_json::json!({
        "schema":if dual {"11d-dual-typed-literal-hook-full-verification-input-v1"} else {"11d-source-fixed-literal-hook-full-verification-input-v1"},
        "sample_kernel_sha256":format!("{:x}",Sha256::digest(&raw)),
        "full_tensor_dimensions_by_degree":{"2":nx,"5":ny},
        "projector_scales":{"2":dx,"5":dy},
        "basis_scale":basis_scale,"normal_form_scale":2,
        "literal_projection_nonzeros":nterms,"ordered_pbw_nonzeros":npbw,
        "full_coefficient_checks":(nx+ny)*MONOMIALS*V,
    });
    std::fs::write(
        path.with_extension("json"),
        serde_json::to_vec_pretty(&report).unwrap(),
    )
    .unwrap();
}

#[test]
fn first_local_lifts_do_not_descend_through_conditional_eq40_four_form() {
    let Some(path) = std::env::var_os("ADYNKRA_FK_FIRST_HOOK_LIFT_JSON") else {
        return;
    };
    let raw = std::fs::read(path).unwrap();
    let witness: serde_json::Value = serde_json::from_slice(&raw).unwrap();
    assert_eq!(
        witness["schema"],
        "11d-first-local-literal-hook-sample-rational-kernel-v1"
    );
    let lifts = witness["kernel_vectors_in_declared_registers"]
        .as_array()
        .unwrap();
    assert_eq!(lifts.len(), V);
    let mut by_lane = Vec::new();
    for lift in lifts {
        let mut coefficients = vec![Vec::new(); S];
        for value in lift.as_array().unwrap() {
            let col = value[0].as_u64().unwrap() as usize;
            if col < H {
                let n = value[1].as_str().unwrap().parse::<i64>().unwrap();
                let d = value[2].as_str().unwrap().parse::<i64>().unwrap();
                coefficients[col % S].push((col / S, Ratio::new(n, d)));
            }
        }
        by_lane.push(coefficients);
    }
    let basis = canonical_gamma_traceless_frame_basis();
    let mut selected = Vec::<SparseRow>::new();
    let mut selected_description = Vec::new();
    const PRIME: u64 = 1073741783;
    let mut tested_rows = 0;
    for (lo, hi) in [(0, 16), (0, 17), (0, 1), (3, 19), (4, 23), (7, 31)] {
        let monomial = OrderedSuperderivativeMonomial {
            exterior_spinor_mask: (1 << lo)|(1 << hi),
            momentum: crate::eleven_dimensional_superderivative_normal_form::FormalMomentumMonomial::constant(),
        };
        let mut coefficients = BTreeMap::<(usize, [u16; V]), SparseRow>::new();
        for (lane, section) in by_lane.iter().enumerate() {
            let mut jet: BTreeMap<usize, ExactQi> = BTreeMap::new();
            for (d, c, sign) in [(hi, lo, 1), (lo, hi, -1)] {
                for &(h, k) in &section[c] {
                    for (&component, w) in &basis[h] {
                        jet.entry(d * S * V + component)
                            .or_insert_with(ExactQi::zero)
                            .add_assign(&w.scaled(&(k * sign)));
                    }
                }
            }
            let mut psi = BTreeMap::new();
            for (mask, value) in physical::solve_conventional_compensators(&jet).psi_three {
                psi.insert(
                    (
                        psi_three_mask_to_target_ordinal(mask).unwrap(),
                        monomial.clone(),
                    ),
                    value,
                );
            }
            let g4 = apply_target_polynomial_columns(four_form_curvature_columns(), &psi).unwrap();
            for ((r, m), q) in g4 {
                assert_eq!(m.exterior_spinor_mask, (1 << lo) | (1 << hi));
                assert_eq!(*q.imaginary.numer(), 0);
                let x = q.real * (9 * 48);
                assert_eq!(*x.denom(), 1);
                if *x.numer() != 0 {
                    coefficients
                        .entry((r, m.momentum.exponents))
                        .or_default()
                        .insert(lane, *x.numer());
                }
            }
        }
        tested_rows += coefficients.len();
        for ((r, p), values) in coefficients {
            selected.push(values.clone());
            if echelon(&selected, PRIME).len() == selected.len() {
                selected_description.push(serde_json::json!({
                    "lower_upper_D":[lo,hi],"target_four_form_row":r,"formal_momentum_exponents":p,
                    "coefficients_scaled_by_432":values,
                }));
            } else {
                selected.pop();
            }
            if selected.len() == V {
                break;
            }
        }
        if selected.len() == V {
            break;
        }
    }
    eprintln!(
        "conditional Eq40 G4 residual on the hook-lift basis: rank {} from {} nonzero rows",
        selected.len(),
        tested_rows
    );
    assert_eq!(selected.len(), V);
    if let Some(out) = std::env::var_os("ADYNKRA_FK_FIRST_HOOK_EQ40_RECEIPT") {
        let report = serde_json::json!({
            "schema":"11d-first-local-gauge-conditional-eq40-exclusion-v1",
            "scope":"Conditional Eq. (40) holonomy candidate only; no physical four-form identification.",
            "basis_sha256":format!("{:x}",Sha256::digest(&raw)),"columns":V,
            "modular_prime":PRIME,"exact_rank":selected.len(),"nonzero_rows_encountered":tested_rows,
            "row_certificate":selected_description,
        });
        std::fs::write(out, serde_json::to_vec_pretty(&report).unwrap()).unwrap();
    }
}

fn check_dual_metric_gauge_lift(axis: usize, expected: &BTreeMap<usize, Ratio<i64>>) {
    // Convert the contravariant source Xi normalization to the covector of
    // the actual component Pauli-Fierz gauge matrix.
    let sign = if axis == 0 { 1 } else { -1 };
    let unit = CanonicalSuperPolynomial::scalar(ExactQi::from_integer(sign));
    let raw = LinearizedFrameSuperfields {
        h: (0..S)
            .map(|s| (s * V + axis, left_multiply_d(s, &unit).unwrap()))
            .collect(),
        scale: unit
            .multiply_momentum(axis)
            .unwrap()
            .scaled(&ExactQi::from_rational(1, 11)),
        ..LinearizedFrameSuperfields::default()
    };
    let corrected =
        crate::eleven_dimensional_h_hat_jet::canonical_dual_physical_frame_representative(&raw)
            .unwrap();
    let mut coefficients = BTreeMap::new();
    for (&slot, poly) in &corrected.h {
        let v = slot % V;
        if v == 0 {
            continue;
        }
        let s = slot / V;
        for (m, x) in &poly.terms {
            assert_eq!(m.exterior_spinor_mask.count_ones(), 1);
            assert!(m.momentum.exponents.iter().all(|&p| p == 0));
            assert_eq!(*x.imaginary.numer(), 0);
            let d = m.exterior_spinor_mask.trailing_zeros() as usize;
            coefficients.insert(((v - 1) * S + s) * S + d, x.real);
        }
    }
    for (m, x) in &corrected.scale.terms {
        assert_eq!(*x.imaginary.numer(), 0);
        assert_eq!(id_monomial(m), WEDGE + axis);
        coefficients.insert(H + WEDGE + axis, x.real);
    }
    coefficients.insert(H + MONOMIALS + axis, Ratio::from_integer(1));
    assert_eq!(
        &coefficients, expected,
        "independent dual vector-gauge lift changed at column {axis}"
    );
}
