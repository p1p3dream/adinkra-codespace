//! Necessary frozen-descendant gate on the four gauge-descending four-forms
//! in the correctly typed dual source. All derivative labels are transported.
use super::*;

#[test]
fn charge_transport_of_descendant_keeps_the_pinned_curl_image() {
    let operator = cached_linearized_gravitino_curl_to_d_f_four_operator();
    for column in [0, 17, 259, 1001, 1759] {
        let curl = SpinForm::from([(column, ExactQi::i().scaled(&rr(7, 43)))]);
        let df = operator.apply_sparse(&curl);
        let lower_df = to_descendant(&charge_transport(&from_descendant(&df), 1));
        let typed = split_lower_spinor_descendant(&lower_df);
        assert!(typed.quotient_representative.is_empty());
        assert_eq!(typed.projected_curl, curl);
    }
}

fn modulo(x: Ratio<i64>, p: i64) -> i64 {
    let inverse = |v: i64| {
        let mut w = v.rem_euclid(p);
        assert_ne!(w, 0);
        let mut k = p - 2;
        let mut a = 1;
        while k != 0 {
            if k % 2 == 1 {
                a = a * w % p;
            }
            w = w * w % p;
            k /= 2;
        }
        a
    };
    x.numer().rem_euclid(p) * inverse(*x.denom()) % p
}

fn coefficient(row: &SpinForm, coordinate: usize) -> Ratio<i64> {
    row.get(&coordinate)
        .map(|z| {
            assert_eq!(*z.imaginary.numer(), 0);
            z.real
        })
        .unwrap_or_else(|| r(0))
}

#[test]
fn four_correctly_typed_candidates_fail_the_unchanged_descendant_relation() {
    let Some(input) = std::env::var_os("ADYNKRA_FK_DUAL_TYPED_FOURFORM_DESCENDANT_INPUT") else {
        return;
    };
    let raw = fs::read(input).unwrap();
    let j: serde_json::Value = serde_json::from_slice(&raw).unwrap();
    assert_eq!(
        j["schema"],
        "11d-dual-typed-fourform-raw-descendant-rank-input-v1"
    );
    let basis = j["candidate_basis"].as_array().unwrap();
    assert_eq!(basis.len(), 4);
    assert_eq!(basis[0][7], 0);
    assert_eq!(basis[1][7], 0);
    assert_eq!(basis[2][7], 0);
    assert_eq!(basis[3][7], 1440);
    let principal_scalar = scalar_d_a3_at_triple([16, 1, 0]);
    let scalar =
        split_lower_spinor_descendant(&to_descendant(&momentum_wedge(&principal_scalar, 3, 0)));
    let scalar_support = [scalar.primitive_four.len(), scalar.primitive_three.len()];
    assert!(scalar_support.iter().sum::<usize>() > 0);
    let scalar_entries = if !scalar.primitive_four.is_empty() {
        &scalar.primitive_four
    } else {
        &scalar.primitive_three
    };

    let p = 1073741783;
    let mut echelon = [None::<[i64; 3]>; 3];
    let mut picks = Vec::new();
    let mut independent_checks = 0;
    'outer: for trial in j["data"].as_array().unwrap() {
        let cols = trial["raw_lower_DF_columns"].as_array().unwrap();
        assert_eq!(cols.len(), 3);
        let sectors = cols
            .iter()
            .map(|x| {
                let pairs = serde_json::from_value::<Vec<(usize, i64)>>(x.clone()).unwrap();
                let packed = pairs
                    .into_iter()
                    .map(|(i, n)| (i, ExactQi::from_integer(n)))
                    .collect::<SpinForm>();
                split_lower_spinor_descendant(&packed)
            })
            .collect::<Vec<_>>();
        independent_checks += 1;
        for (k, range) in [(0_usize, S * 330), (1_usize, S * 165)] {
            for at in 0..range {
                let exact: [Ratio<i64>; 3] = std::array::from_fn(|i| {
                    let x = if k == 0 {
                        &sectors[i].primitive_four
                    } else {
                        &sectors[i].primitive_three
                    };
                    coefficient(x, at)
                });
                let mut v = exact.map(|q| modulo(q, p));
                for c in 0..3 {
                    if v[c] == 0 {
                        continue;
                    }
                    if let Some(prior) = &echelon[c] {
                        let x = v[c];
                        for m in c..3 {
                            v[m] = (v[m] - x * prior[m]).rem_euclid(p);
                        }
                    } else {
                        let inv = modulo(rr(1, v[c]), p);
                        for z in &mut v[c..] {
                            *z = *z * inv % p;
                        }
                        echelon[c] = Some(v);
                        picks.push(serde_json::json!({
                            "momentum":trial["momentum_axis"],"descending_D4":trial["descending_D4"],
                            "free_spatial_H":trial["free_spatial_H"],"primitive_degree":if k==0 {4}else{3},
                            "target_register":at,"row_num_den":exact.map(|q|[*q.numer(),*q.denom()]),
                        }));
                        break;
                    }
                }
                if picks.len() == 3 {
                    break 'outer;
                }
            }
        }
    }
    eprintln!(
        "correctly typed frozen descendant: scalar supports {scalar_support:?}, H-only quotient rank {} from {independent_checks} coefficient inputs",
        picks.len()
    );
    assert_eq!(picks.len(), 3);
    let residue_matrix = picks
        .iter()
        .map(|j| {
            serde_json::from_value::<Vec<[i64; 2]>>(j["row_num_den"].clone())
                .unwrap()
                .into_iter()
                .map(|[n, d]| modulo(rr(n, d), p))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut det = 0i128;
    for i in 0..3 {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        let x = |r: usize, c: usize| i128::from(residue_matrix[r][c]);
        det = (det + x(0, i) * (x(1, j) * x(2, k) - x(1, k) * x(2, j))).rem_euclid(i128::from(p));
    }
    assert_ne!(det, 0);
    let (&scalar_row, scalar_val) = scalar_entries.first_key_value().unwrap();
    if let Some(out) = std::env::var_os("ADYNKRA_FK_DUAL_TYPED_FOURFORM_DESCENDANT_RECEIPT") {
        let receipt = serde_json::json!({
            "schema":"11d-dual-typed-fourform-frozen-descendant-rank-v1",
            "input_sha256":format!("{:x}",Sha256::digest(&raw)),
            "principal_H_only_quotient_rank":3,
            "prime":p,"H_only_determinant_mod_prime":det as i64,"H_only_rank_rows":picks,
            "scalar_primitive_four_and_three_support":scalar_support,
            "scalar_nonzero_first_row":scalar_row,
            "scalar_nonzero_first_coefficient":[*scalar_val.real.numer(),*scalar_val.real.denom()],
            "scalar_slot_normalization":"fixed nonzero factor stripped; only column 3 has a scalar block",
            "joint_obstruction_rank":4,"kernel_dimension_in_four_curvature_lines":0,
            "scope":"Preserving the correctly typed metric gauge, these four weight-five curvature candidates admit no nonzero linear combination obeying the unchanged D F -> gravitino-curl relation. Higher weights or a genuine physical correction of that relation are not decided.",
        });
        fs::write(out, serde_json::to_vec_pretty(&receipt).unwrap()).unwrap();
    }
}

use crate::eleven_dimensional_target_equation_complex::{
    ExactPolynomialMatrix, TargetSector, target_sector_complex,
};

fn exact_term(nr: i64, dr: i64, ni: i64, di: i64) -> ExactQi {
    ExactQi {
        real: rr(nr, dr),
        imaginary: rr(ni, di),
    }
}

fn apply_linear_or_constant(
    operator: &ExactPolynomialMatrix,
    input: &SpinForm,
    axis: Option<usize>,
) -> SpinForm {
    let mut output = SpinForm::new();
    for (&column, z) in input {
        for (row, w) in operator.column_terms(column) {
            let powers = w.monomial.exponents;
            let valid = if let Some(a) = axis {
                powers[a] == 1 && powers.iter().sum::<u8>() == 1
            } else {
                assert!(powers.iter().all(|&x| x == 0));
                true
            };
            if valid {
                let q = exact_term(
                    w.real_numerator,
                    w.real_denominator,
                    w.imaginary_numerator,
                    w.imaginary_denominator,
                );
                add_sparse(&mut output, row, z.multiply(&q));
            }
        }
    }
    output
}

fn source_columns(trial: &serde_json::Value, key: &str) -> Vec<SpinForm> {
    trial[key]
        .as_array()
        .unwrap()
        .iter()
        .map(|col| {
            serde_json::from_value::<Vec<(usize, i64)>>(col.clone())
                .unwrap()
                .into_iter()
                .map(|(i, n)| (i, ExactQi::from_integer(n)))
                .collect()
        })
        .collect()
}

fn rank_exact(rows: Vec<SpinForm>) -> usize {
    let mut pivots = BTreeMap::<usize, SpinForm>::new();
    for mut row in rows {
        while let Some((&c, v)) = row.first_key_value() {
            if let Some(leading) = pivots.get(&c) {
                let negative = v.scaled(&r(-1));
                for (&k, x) in leading {
                    add_sparse(&mut row, k, x.multiply(&negative));
                }
            } else {
                let norm = v.real * v.real + v.imaginary * v.imaginary;
                let inv = ExactQi {
                    real: v.real / norm,
                    imaginary: -v.imaginary / norm,
                };
                for value in row.values_mut() {
                    *value = value.multiply(&inv);
                }
                pivots.insert(c, row);
                break;
            }
        }
    }
    pivots.len()
}

fn polynomial_rows(operator: &ExactPolynomialMatrix, p: [i64; V]) -> Vec<SpinForm> {
    let mut rows = vec![SpinForm::new(); operator.rows()];
    for col in 0..operator.columns() {
        for (row, coefficient) in operator.column_terms(col) {
            let scalar = coefficient
                .monomial
                .exponents
                .iter()
                .zip(p)
                .map(|(&k, m)| m.pow(u32::from(k)))
                .product::<i64>();
            let x = exact_term(
                coefficient.real_numerator,
                coefficient.real_denominator,
                coefficient.imaginary_numerator,
                coefficient.imaginary_denominator,
            )
            .scaled(&r(scalar));
            add_sparse(&mut rows[row], col, x);
        }
    }
    rows
}

fn null_fiber_trace_gate() -> (usize, usize, usize, usize) {
    let p = crate::eleven_dimensional_free_complex::NULL_MOMENTUM;
    let sector = target_sector_complex(TargetSector::RaritaSchwinger);
    let e = polynomial_rows(&sector.euler_lagrange, p);
    let g = polynomial_rows(&sector.gauge, p);
    let erank = rank_exact(e.clone());
    let grank = rank_exact(g.clone());
    let mut trace_rows = vec![SpinForm::new(); S];
    let mut trace_gauge = vec![SpinForm::new(); S];
    for axis in 0..V {
        for s in 0..S {
            let (d, b) = gamma_columns()[axis][s];
            add_sparse(&mut trace_rows[d], axis * S + s, ExactQi::from_integer(b));
            for (&c, x) in &g[axis * S + s] {
                add_sparse(&mut trace_gauge[d], c, x.scaled(&r(b)));
            }
        }
    }
    let mut stack = e;
    stack.extend(trace_rows);
    let both = rank_exact(stack);
    let tg = rank_exact(trace_gauge);
    (erank, grank, both, tg)
}

#[test]
fn gauge_descended_potential_split_reaches_the_rarita_target_and_noether() {
    let Some(input) = std::env::var_os("ADYNKRA_FK_DUAL_TYPED_FOURFORM_DESCENDANT_INPUT") else {
        return;
    };
    let raw = fs::read(input).unwrap();
    let j: serde_json::Value = serde_json::from_slice(&raw).unwrap();
    let strict =
        fs::read(std::env::var_os("ADYNKRA_FK_DUAL_STRICT_THREEFORM_RECEIPT").unwrap()).unwrap();
    let a: serde_json::Value = serde_json::from_slice(&strict).unwrap();
    assert_eq!(a["strict_shifted_potential_gauge_rank"], 0);
    assert_eq!(a["independent_curvature_lines"], 4);
    assert_eq!(
        a["gauge_and_dictionary_reference"][0],
        j["source_gauge_receipt_sha256"]
    );
    let sector = target_sector_complex(TargetSector::RaritaSchwinger);
    let mut support = [[0usize; 3]; 4];
    let mut euler_rows = Vec::<SpinForm>::new();
    let mut noether_checks = 0;
    let mut samples = 0;
    let mut first_good = vec![None; 4];
    let mut rows_collector = |cols: Vec<SpinForm>,
                              trace_sub: &mut [[usize; 3]; 4],
                              euler_rows: &mut Vec<SpinForm>,
                              record: serde_json::Value| {
        assert_eq!(cols.len(), 4);
        let mut columns = Vec::new();
        for (column, form) in cols.iter().enumerate() {
            let transported = charge_transport(form, -1);
            let x = split_lower_spinor_three_form_potential(form);
            trace_sub[column][0] += x.gravitino_potential.len();
            let gamma_free = band(&x.gravitino_potential, 1, 0);
            trace_sub[column][1] += gamma_free.len();
            if first_good[column].is_none() && !gamma_free.is_empty() {
                first_good[column] = Some(record.clone());
            }
            let mut extras = x.primitive_three.clone();
            axpy(&mut extras, &act::<true>(&x.primitive_two, 2), r(1));
            let mut all = extras.clone();
            axpy(
                &mut all,
                &act::<true>(&act::<true>(&x.gravitino_potential, 1), 2),
                rr(-1, 4),
            );
            assert_eq!(all, transported);
            let euler = (0..V)
                .map(|axis| {
                    let curl = momentum_wedge(&x.gravitino_potential, 1, axis);
                    let physical_curl = apply_linear_or_constant(
                        &sector.curvature,
                        &x.gravitino_potential,
                        Some(axis),
                    );
                    assert_eq!(physical_curl, curl);
                    let mut answer = to_descendant(&momentum_wedge(&extras, 3, axis));
                    axpy(
                        &mut answer,
                        &cached_linearized_gravitino_curl_to_d_f_four_operator()
                            .apply_sparse(&curl),
                        r(1),
                    );
                    assert_eq!(
                        answer,
                        to_descendant(&momentum_wedge(&transported, 3, axis))
                    );
                    assert!(
                        apply_linear_or_constant(&sector.bianchi, &curl, Some(axis)).is_empty()
                    );
                    let e = apply_linear_or_constant(&sector.curvature_to_euler, &curl, None);
                    assert_eq!(
                        e,
                        apply_linear_or_constant(
                            &sector.euler_lagrange,
                            &x.gravitino_potential,
                            Some(axis)
                        )
                    );
                    trace_sub[column][2] += e.len();
                    e
                })
                .collect::<Vec<_>>();
            for a in 0..V {
                for b in 0..=a {
                    let mut n = apply_linear_or_constant(&sector.noether, &euler[a], Some(b));
                    if b != a {
                        axpy(
                            &mut n,
                            &apply_linear_or_constant(&sector.noether, &euler[b], Some(a)),
                            r(1),
                        );
                    }
                    assert!(n.is_empty());
                    noether_checks += 1;
                }
            }
            columns.push(euler);
        }
        for axis in 0..V {
            let mut combined = BTreeMap::<usize, SpinForm>::new();
            for (c, values) in columns.iter().enumerate() {
                for (&row, x) in &values[axis] {
                    add_sparse(combined.entry(row).or_default(), c, x.clone());
                }
            }
            euler_rows.extend(combined.into_values());
        }
        samples += 1;
    };
    for trial in j["data"].as_array().unwrap().iter().take(8) {
        let df = source_columns(trial, "raw_lower_DF_columns");
        let mut da = source_columns(trial, "raw_lower_DA_columns");
        let axis = trial["momentum_axis"].as_u64().unwrap() as usize;
        for (input, descendant) in da.iter().zip(df) {
            assert_eq!(to_descendant(&momentum_wedge(input, 3, axis)), descendant);
        }
        da.push(SpinForm::new());
        // These are H-only degree-4 symbols. Exact potential shifts all
        // contain explicit momentum and not alter this leading coefficient.
        rows_collector(
            da,
            &mut support,
            &mut euler_rows,
            serde_json::json!({
             "free_H":trial["free_spatial_H"],"D4":trial["descending_D4"]}),
        );
    }
    let h_only_rank = rank_exact(euler_rows.clone());
    rows_collector(
        vec![
            SpinForm::new(),
            SpinForm::new(),
            SpinForm::new(),
            scalar_d_a3_at_triple([16, 1, 0]),
        ],
        &mut support,
        &mut euler_rows,
        serde_json::json!({"scalar_D3":[16,1,0]}),
    );
    let rank = rank_exact(euler_rows);
    assert!(support.iter().take(3).any(|x| x[1] > 0));
    assert!(rank > 0);
    let (erank, grank, stack_rank, trace_gauge_rank) = null_fiber_trace_gate();
    let trace_ker = S * V - stack_rank;
    let pure_gauge = grank - trace_gauge_rank;
    let physical = trace_ker - pure_gauge;
    assert_eq!(S * V - erank - grank, 128);
    assert_eq!(physical, 128);
    eprintln!(
        "typed potential split: leading Euler operator rank {rank}, H-only rank {h_only_rank}, support {support:?}, target gamma-traceless physical null quotient {physical}"
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_DUAL_TYPED_POTENTIAL_EULER_RECEIPT") {
        let receipt = serde_json::json!({
            "schema":"11d-strict-dual-potential-split-rarita-euler-v1",
            "raw_input_sha256":format!("{:x}",Sha256::digest(&raw)),
            "strict_threeform_receipt_sha256":format!("{:x}",Sha256::digest(&strict)),
            "sample_blocks":samples,"formal_noether_coefficient_checks":noether_checks,
            "supports_potential_gamma_traceless_and_Euler":support,
            "nonzero_gamma_traceless_witnesses":first_good,
            "sample_rank_H_only_Euler":h_only_rank,"sample_rank_all_Euler":rank,
            "null_target_rank_E_and_gauge":[erank,grank],
            "null_gamma_traceless_kernel_and_gauge":[trace_ker,pure_gauge],
            "null_physical_gamma_traceless_quotient":physical,
            "scope":"The exact strict A3 identity implies descent of its gravitino and auxiliary projections; coefficient probes verify nontriviality and standard target Euler/Noether. The nonzero equivariant leading gamma-traceless H jet image contains the target 320 representation, so the individual gravitino jet branch can hit the target null 128. No coupled on-shell source cohomology, physical relative coefficient, or full frozen descendant claim.",
        });
        fs::write(out, serde_json::to_vec_pretty(&receipt).unwrap()).unwrap();
    }
}

fn typed_metric_coefficient_ranks() -> (usize, usize, usize) {
    use crate::eleven_dimensional_h_hat_jet::canonical_gamma_traceless_frame_basis;
    let charge = real_charge();
    let mut labels = [[0usize; V]; V];
    let mut coordinates = 0;
    for i in 0..V {
        for j in i..V {
            labels[i][j] = coordinates;
            labels[j][i] = coordinates;
            coordinates += 1;
        }
    }
    assert_eq!(coordinates, 66);
    let mut rows = vec![SpinForm::new(); coordinates];
    let projector = eq25_dh_to_bosonic_frame_operator();
    for (h, raw) in canonical_gamma_traceless_frame_basis()
        .into_iter()
        .enumerate()
    {
        for (&slot, x) in &raw {
            let s = slot / V;
            let v = slot % V;
            for t in 0..S {
                let c = i64::from(charge[t][s]);
                if c == 0 {
                    continue;
                }
                for d in 0..S {
                    let column = (d * S + t) * V + v;
                    for u in &projector.columns[column] {
                        assert_eq!(u.row % V, v);
                        let f = u.row / V;
                        let metric_factor = -lorentz_sign(v) * (if f == v { 2 } else { 1 });
                        add_sparse(
                            &mut rows[labels[f][v]],
                            h * S + d,
                            u.coefficient.multiply(x).scaled(&r(c * metric_factor)),
                        );
                    }
                }
            }
        }
    }
    let mut trace = SpinForm::new();
    for i in 0..V {
        axpy(&mut trace, &rows[labels[i][i]], r(lorentz_sign(i)));
    }
    let trace_entries = trace.len();
    let h_rank = rank_exact(rows.clone());
    for i in 0..V {
        add_sparse(
            &mut rows[labels[i][i]],
            320 * S,
            ExactQi::from_integer(-2 * lorentz_sign(i)),
        );
    }
    (h_rank, rank_exact(rows), trace_entries)
}

#[test]
fn strict_dual_component_jet_images_reach_all_free_null_polarization_types() {
    let Some(input) = std::env::var_os("ADYNKRA_FK_DUAL_TYPED_FOURFORM_DESCENDANT_INPUT") else {
        return;
    };
    let typed = fs::read(input).unwrap();
    let j: serde_json::Value = serde_json::from_slice(&typed).unwrap();
    let strict =
        fs::read(std::env::var_os("ADYNKRA_FK_DUAL_STRICT_THREEFORM_RECEIPT").unwrap()).unwrap();
    let z: serde_json::Value = serde_json::from_slice(&strict).unwrap();
    assert_eq!(
        z["gauge_and_dictionary_reference"][0],
        j["source_gauge_receipt_sha256"]
    );
    assert_eq!(z["strict_shifted_potential_gauge_rank"], 0);
    let (h_rank, metric_rank, tr) = typed_metric_coefficient_ranks();
    assert_eq!((h_rank, metric_rank, tr), (65, 66, 0));
    let mut coupled_candidate = None;
    'outer: for (sample, trial) in j["data"].as_array().unwrap().iter().enumerate() {
        for (i, col) in source_columns(trial, "raw_lower_DA_columns")
            .into_iter()
            .enumerate()
        {
            if col.is_empty() {
                continue;
            }
            let psi = split_lower_spinor_three_form_potential(&col).gravitino_potential;
            let g_free = band(&psi, 1, 0);
            if !g_free.is_empty() {
                let (&at, val) = g_free.first_key_value().unwrap();
                let (&a, b) = col.first_key_value().unwrap();
                coupled_candidate = Some(serde_json::json!({
                    "retained_threeform_line_zero_based":i,
                    "bound_exact_potential_shift":z["add_to_each_potential_the_exact_potential_multiples"][i],
                    "sample":sample,"input_D4":trial["descending_D4"],"input_H_free_slot":trial["free_spatial_H"],
                    "lower_DA_register_and_coefficient":[a,*b.real.numer()],
                    "gamma_traceless_gravitino_register":at,
                    "gravitino_coefficient_num_den":[*val.real.numer(),*val.real.denom()],
                }));
                break 'outer;
            }
        }
    }
    let candidate = coupled_candidate.expect("no confirmed 320 in any strict potential");
    let p = crate::eleven_dimensional_free_complex::NULL_MOMENTUM;
    let mut spectrum = Vec::new();
    for (sector, count) in [(TargetSector::Graviton, 44), (TargetSector::FourForm, 84)] {
        let complex = target_sector_complex(sector);
        assert!(complex.euler_lagrange.multiply(&complex.gauge).is_zero());
        let e = rank_exact(polynomial_rows(&complex.euler_lagrange, p));
        let g = rank_exact(polynomial_rows(&complex.gauge, p));
        assert_eq!(complex.gauge.rows() - e - g, count);
        spectrum.push((count, e, g));
    }
    let (_, g, stack, tg) = null_fiber_trace_gate();
    assert_eq!(S * V - stack - (g - tg), 128);
    eprintln!(
        "strict dual component jet witnesses: metric {metric_rank}, A3 has full invariant 165, gravitino has 320; null target 44+84|128"
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_DUAL_COMPONENT_JET_RECEIPT") {
        let report = serde_json::json!({
            "schema":"11d-dual-typed-strict-component-jet-reachability-v1",
            "typed_source_input_sha256":format!("{:x}",Sha256::digest(&typed)),
            "strict_potential_receipt_sha256":format!("{:x}",Sha256::digest(&strict)),
            "independent_gamma_traceless_metric_jet_rank":h_rank,
            "metric_rank_including_independent_scale":metric_rank,
            "leading_A3_contains_the_target_165":true,
            "leading_gravitino_contains_target_gamma_traceless_320":true,
            "single_strict_candidate_for_both_A3_and_gravitino":candidate,
            "triangular_independent_source_exterior_orders":{"metric_H":1,"three_form_H":3,"gravitino_H":4},
            "target_free_null_momentum":p,
            "bosonic_null_counts_and_E_gauge_ranks":spectrum,
            "fermionic_null_gamma_traceless_target_count":128,
            "scope":"Component-jet reachability of the physical polarization types in the auxiliary-extended target split. This is not source Euler cohomology, relative normalization, or an off-shell multiplet certificate.",
        });
        fs::write(out, serde_json::to_vec_pretty(&report).unwrap()).unwrap();
    }
}

#[test]
fn a_single_typed_combination_covers_the_full_component_target_jet_space() {
    let Some(input) = std::env::var_os("ADYNKRA_FK_DUAL_TYPED_FOURFORM_DESCENDANT_INPUT") else {
        return;
    };
    let typed = fs::read(input).unwrap();
    let j: serde_json::Value = serde_json::from_slice(&typed).unwrap();
    let strict =
        fs::read(std::env::var_os("ADYNKRA_FK_DUAL_STRICT_THREEFORM_RECEIPT").unwrap()).unwrap();
    let z: serde_json::Value = serde_json::from_slice(&strict).unwrap();
    let inventory =
        fs::read(std::env::var_os("ADYNKRA_FK_WEIGHT4_GRAVITINO_HOM").unwrap()).unwrap();
    let inv: serde_json::Value = serde_json::from_slice(&inventory).unwrap();
    assert_eq!(
        z["gauge_and_dictionary_reference"][0],
        j["source_gauge_receipt_sha256"]
    );
    assert_eq!(z["strict_shifted_potential_gauge_rank"], 0);
    assert_eq!(
        inv["operators"]["weight4_gravitino_potential"]["Psi_D3_p0"],
        serde_json::json!({"32":1,"320":0})
    );
    let (h_rank, metric_rank, tr) = typed_metric_coefficient_ranks();
    assert_eq!((h_rank, metric_rank, tr), (65, 66, 0));
    let mut h_statement = None;
    'outer: for lambda in [1, 2, 3] {
        for (sample, trial) in j["data"].as_array().unwrap().iter().enumerate() {
            let mut combined = source_columns(trial, "raw_lower_DA_columns").remove(0);
            let pairs = serde_json::from_value::<Vec<(usize, i64)>>(
                trial["fourth_raw_lower_DA_column"].clone(),
            )
            .unwrap();
            let fourth = pairs
                .into_iter()
                .map(|(i, n)| (i, ExactQi::from_integer(n)))
                .collect::<SpinForm>();
            axpy(&mut combined, &fourth, r(lambda));
            let gravitino = split_lower_spinor_three_form_potential(&combined).gravitino_potential;
            let gamma_free = band(&gravitino, 1, 0);
            if !gamma_free.is_empty() {
                let (&row, x) = gamma_free.first_key_value().unwrap();
                let (&potential_coefficient, y) = combined.first_key_value().unwrap();
                h_statement = Some((
                    lambda,
                    serde_json::json!({"sample":sample,"free_H":trial["free_spatial_H"],
                    "D4":trial["descending_D4"],"graded_DA_nonzero":[potential_coefficient,*y.real.numer(),*y.real.denom()],
                    "gamma_traceless_gravitino_witness":[row,*x.real.numer(),*x.real.denom()]}),
                ));
                break 'outer;
            }
        }
    }
    let (lambda, witness) = h_statement.unwrap();
    let scalar_d_a = scalar_d_a3_at_triple([16, 1, 0]);
    let s = split_lower_spinor_three_form_potential(&scalar_d_a).gravitino_potential;
    assert!(band(&s, 1, 0).is_empty());
    let trace = act::<false>(&s, 1);
    assert!(!trace.is_empty());
    let (&scalar_row, scalar_z) = trace.first_key_value().unwrap();
    let coeffs = serde_json::from_value::<[i64; 4]>(
        z["add_to_each_potential_the_exact_potential_multiples"].clone(),
    )
    .unwrap();
    let shift = coeffs[0] + lambda * coeffs[3];
    eprintln!(
        "strict A0 + {lambda} A3 + ({shift}) Exact reaches component metric 66, three-form 165 and gravitino 352"
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_DUAL_COMPLETE_JET_RECEIPT") {
        let report = serde_json::json!({
            "schema":"11d-dual-typed-full-component-jet-target-lift-v1",
            "typed_source_input_sha256":format!("{:x}",Sha256::digest(&typed)),
            "strict_potential_receipt_sha256":format!("{:x}",Sha256::digest(&strict)),
            "spinor_Hom_inventory_sha256":format!("{:x}",Sha256::digest(&inventory)),
            "type":"One source-covariant gauge-descended local potential with the auxiliary-extended descendant",
            "linear_combination_of_raw_potentials_and_exact":[1,0,0,lambda,shift],
            "metric_rank":metric_rank,
            "A3_highest_jet_irrep_dimension":165,
            "gravitino_independent_highest_jet_irreps":[320,32],
            "gravitino_potential_rank":352,
            "H_witness":witness,
            "scalar_trace_witness":[scalar_row,*scalar_z.real.numer(),*scalar_z.real.denom()],
            "leading_source_jet_orders":{"h":"H(D) + independent Psi0","A3":"H(D3)",
                "psi":"H(D4) + independent Psi(D3)"},
            "polynomial_component_jet_right_inverse":"Top derivative blocks have constant full target rank; the remaining momentum-dependent terms are lower triangular in these source jet orders, so a finite triangular solve yields polynomial right inverses. Compose with target gauge maps to lift component gauge directions.",
            "scope":"Free component jets at a fixed spacetime point, not a local operator on full source superfields. Does not identify coupled Euler cohomology or preserve the original unextended descendant relation.",
        });
        fs::write(out, serde_json::to_vec_pretty(&report).unwrap()).unwrap();
    }
}

#[test]
fn export_typed_metric_null_clifford_section_fixture() {
    use crate::eleven_dimensional_h_hat_jet::canonical_gamma_traceless_frame_basis;
    let Some(out) = std::env::var_os("ADYNKRA_FK_NULL_METRIC_SECTION_FIXTURE") else {
        return;
    };
    let charge = real_charge();
    let mut forms = Vec::new();
    let mut row = [[0usize; V]; V];
    for i in 0..V {
        for j in i..V {
            row[i][j] = forms.len();
            row[j][i] = forms.len();
            forms.push([i, j]);
        }
    }
    let operator = eq25_dh_to_bosonic_frame_operator();
    let mut columns = Vec::new();
    for raw in canonical_gamma_traceless_frame_basis() {
        let mut emitted = BTreeMap::<(usize, usize), ExactQi>::new();
        for (&slot, coefficient) in &raw {
            let s = slot / V;
            let a = slot % V;
            for t in 0..S {
                let c = i64::from(charge[t][s]);
                if c == 0 {
                    continue;
                }
                for d in 0..S {
                    let input = (d * S + t) * V + a;
                    for o in &operator.columns[input] {
                        assert_eq!(o.row % V, a);
                        let b = o.row / V;
                        let factor = -lorentz_sign(a) * if a == b { 2 } else { 1 };
                        let key = (d, row[a][b]);
                        let v = emitted.entry(key).or_insert_with(ExactQi::zero);
                        v.add_assign(&o.coefficient.multiply(coefficient).scaled(&r(factor * c)));
                        if v.is_zero() {
                            emitted.remove(&key);
                        }
                    }
                }
            }
        }
        columns.push(
            emitted
                .into_iter()
                .map(|((d, i), z)| {
                    (
                        d,
                        i,
                        [
                            *z.real.numer(),
                            *z.real.denom(),
                            *z.imaginary.numer(),
                            *z.imaginary.denom(),
                        ],
                    )
                })
                .collect::<Vec<_>>(),
        );
    }
    assert_eq!(columns.len(), 320);
    fs::write(
        out,
        serde_json::to_vec(&serde_json::json!({
            "schema":"11d-typed-metric-null-Clifford-section-fixture-v1",
            "h_component_labels":forms,"typed_H_columns":columns,
            "Psi_coefficients":"-2 eta"
        }))
        .unwrap(),
    )
    .unwrap();
}
