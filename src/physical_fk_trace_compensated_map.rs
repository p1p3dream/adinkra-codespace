//! Local polynomial realization of the auxiliary-corrected A3/psi sector.
//! The unconstrained odd spinor two-form is the direct sum 1408+320+32.
//! Only its first two bands feed A3; its trace spinor is a compensator.
use super::*;
use crate::eleven_dimensional_superderivative_normal_form::{
    CanonicalSuperPolynomial, FormalMomentumMonomial, OrderedSuperderivativeMonomial,
    left_multiply_d,
};

#[path = "physical_fk_trace_compensated_full_source.rs"]
pub(crate) mod full_source;

pub(crate) type LocalColumn = BTreeMap<(usize, OrderedSuperderivativeMonomial), ExactQi>;

#[derive(Default)]
pub(crate) struct TraceCompensatedColumn {
    pub threeform_potential: LocalColumn,
    pub gravitino_potential: LocalColumn,
    pub primitive_three: LocalColumn,
    pub primitive_two: LocalColumn,
}

pub(crate) struct TraceCompensatedCurvatureColumn {
    pub fourform: LocalColumn,
    pub rarita_curl: LocalColumn,
    pub primitive_descendant: LocalColumn,
}

fn coefficient(
    out: &mut LocalColumn,
    row: usize,
    monomial: &OrderedSuperderivativeMonomial,
    z: ExactQi,
) {
    let key = (row, monomial.clone());
    let item = out.entry(key.clone()).or_insert_with(ExactQi::zero);
    item.add_assign(&z);
    if item.is_zero() {
        out.remove(&key);
    }
}

fn put_form(out: &mut LocalColumn, monomial: &OrderedSuperderivativeMonomial, values: SpinForm) {
    for (row, z) in values {
        coefficient(out, row, monomial, z);
    }
}

fn grade_rows(col: &LocalColumn) -> BTreeMap<OrderedSuperderivativeMonomial, SpinForm> {
    let mut result = BTreeMap::<_, SpinForm>::new();
    for ((row, m), z) in col {
        add_sparse(result.entry(m.clone()).or_default(), *row, z.clone());
    }
    result
}

fn curl(column: &LocalColumn, degree: usize, spinor: bool) -> Result<LocalColumn, String> {
    let mut output = LocalColumn::new();
    for (word, values) in grade_rows(column) {
        let input = if spinor {
            values
        } else {
            values.into_iter().map(|(r, z)| (r * S, z)).collect()
        };
        for a in 0..V {
            let m = OrderedSuperderivativeMonomial {
                exterior_spinor_mask: word.exterior_spinor_mask,
                momentum: word.momentum.multiply_variable(a)?,
            };
            for (k, value) in momentum_wedge(&input, degree, a) {
                coefficient(&mut output, if spinor { k } else { k / S }, &m, value);
            }
        }
    }
    Ok(output)
}

impl TraceCompensatedColumn {
    /// Physical four-form, Rarita curl, and the closed primitive correction
    /// in the transported fundamental-spinor convention.
    pub(crate) fn curvatures(&self) -> Result<TraceCompensatedCurvatureColumn, String> {
        let mut primitive = self.primitive_three.clone();
        for (m, values) in grade_rows(&self.primitive_two) {
            put_form(&mut primitive, &m, act::<true>(&values, 2));
        }
        Ok(TraceCompensatedCurvatureColumn {
            fourform: curl(&self.threeform_potential, 3, false)?,
            rarita_curl: curl(&self.gravitino_potential, 1, true)?,
            primitive_descendant: curl(&primitive, 3, true)?,
        })
    }
}

fn words() -> Result<Vec<CanonicalSuperPolynomial>, String> {
    let one = CanonicalSuperPolynomial::scalar(ExactQi::one());
    (0..S).map(|j| left_multiply_d(j, &one)).collect()
}

fn potential_and_connection(source: &SpinForm) -> Result<(LocalColumn, SpinForm), String> {
    let first = words()?;
    let u0 = band(source, 2, 0);
    let u1 = band(source, 2, 1);
    let mut u = u0.clone();
    axpy(&mut u, &u1, r(1));
    let mut z = scale(u0, rr(28, 25));
    axpy(&mut z, &u1, rr(8, 11));
    axpy(&mut z, &band(source, 2, 2), r(1));

    let mut a3 = LocalColumn::new();
    for (&i, value) in &u {
        let mask = form_layout(2).index_to_mask[i / S];
        for a in 0..V {
            let bit = 1u16 << a;
            if mask & bit != 0 {
                continue;
            }
            let (d, g) = gamma_columns()[a][i % S];
            let sign = if (mask & (bit - 1)).count_ones() % 2 == 0 {
                1
            } else {
                -1
            };
            let row = form_layout(3).mask_to_index[(mask | bit) as usize].unwrap();
            let multiplier = value.times_i().scaled(&rr(-sign * g * lorentz_sign(a), 16));
            for (m, x) in &first[d].terms {
                coefficient(&mut a3, row, m, multiplier.multiply(x));
            }
        }
    }
    Ok((a3, z))
}

fn from_potential_and_connection(
    a3: LocalColumn,
    z: LocalColumn,
) -> Result<TraceCompensatedColumn, String> {
    let mut out = TraceCompensatedColumn {
        threeform_potential: a3,
        ..Default::default()
    };
    let mut DA = BTreeMap::<OrderedSuperderivativeMonomial, SpinForm>::new();
    for ((row, m), value) in &out.threeform_potential {
        let poly = CanonicalSuperPolynomial {
            terms: BTreeMap::from([(m.clone(), value.clone())]),
        };
        for d in 0..S {
            for (w, c) in left_multiply_d(d, &poly)?.terms {
                add_sparse(DA.entry(w).or_default(), row * S + d, c);
            }
        }
    }
    for values in DA.values_mut() {
        *values = charge_transport(values, -1);
    }
    for ((row, m), value) in curl(&z, 2, true)? {
        add_sparse(DA.entry(m).or_default(), row, value.scaled(&r(-1)));
    }
    for (m, values) in DA {
        let parts = split_three_form_potential(&values);
        put_form(&mut out.gravitino_potential, &m, parts.gravitino_potential);
        put_form(&mut out.primitive_three, &m, parts.primitive_three);
        put_form(&mut out.primitive_two, &m, parts.primitive_two);
    }
    Ok(out)
}

fn action(source: &SpinForm) -> Result<TraceCompensatedColumn, String> {
    let (a3, z) = potential_and_connection(source)?;
    let mut track = LocalColumn::new();
    put_form(
        &mut track,
        &OrderedSuperderivativeMonomial {
            exterior_spinor_mask: 0,
            momentum: FormalMomentumMonomial::constant(),
        },
        z,
    );
    from_potential_and_connection(a3, track)
}

/// A literal PBW operator column. Source coordinates are form-major
/// (two-form, fundamental spinor), with all three bands present.
pub(crate) fn trace_compensated_source_column(
    source: usize,
) -> Result<TraceCompensatedColumn, String> {
    if source >= 55 * S {
        return Err("trace-compensated source index out of range".into());
    }
    action(&SpinForm::from([(source, ExactQi::one())]))
}

/// The target two-form parameter column, with its canonical local lift.
pub(crate) fn trace_compensated_b_gauge_column(pair: usize) -> Result<LocalColumn, String> {
    if pair >= 55 {
        return Err("three-form gauge parameter index out of range".into());
    }
    let mut out = LocalColumn::new();
    for (d, word) in words()?.into_iter().enumerate() {
        let db = charge_transport(&SpinForm::from([(pair * S + d, ExactQi::one())]), -1);
        let mut shape = scale(band(&db, 2, 0), rr(25, 28));
        axpy(&mut shape, &band(&db, 2, 1), rr(11, 8));
        axpy(&mut shape, &band(&db, 2, 2), r(1));
        for m in word.terms.keys() {
            put_form(&mut out, m, shape.clone());
        }
    }
    Ok(out)
}

/// The ordinary local Rarita gauge parameter, acting purely in the trace band.
pub(crate) fn trace_compensated_epsilon_gauge_column(
    epsilon: usize,
) -> Result<LocalColumn, String> {
    if epsilon >= S {
        return Err("Rarita gauge parameter index out of range".into());
    }
    let seed = SpinForm::from([(epsilon, ExactQi::one().scaled(&rr(1, 4)))]);
    let mut out = LocalColumn::new();
    put_form(
        &mut out,
        &OrderedSuperderivativeMonomial {
            exterior_spinor_mask: 0,
            momentum: FormalMomentumMonomial::constant(),
        },
        act::<true>(&act::<true>(&seed, 0), 1),
    );
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eleven_dimensional_target_equation_complex::{TargetSector, target_sector_complex};

    fn apply_map_after_gauge(gauge: &LocalColumn) -> TraceCompensatedColumn {
        let mut a3 = LocalColumn::new();
        let mut z = LocalColumn::new();
        for (after, seed) in grade_rows(gauge) {
            let (potential, connection) = potential_and_connection(&seed).unwrap();
            put_form(&mut z, &after, connection);
            for ((row, m), value) in potential {
                // Apply the emitted left operator to each gauge monomial.
                let mut poly = CanonicalSuperPolynomial {
                    terms: BTreeMap::from([(after.clone(), value)]),
                };
                for d in 0..S {
                    if m.exterior_spinor_mask & (1 << d) != 0 {
                        poly = left_multiply_d(d, &poly).unwrap();
                    }
                }
                for a in 0..V {
                    for _ in 0..m.momentum.exponents[a] {
                        poly = poly.multiply_momentum(a).unwrap();
                    }
                }
                for (w, c) in poly.terms {
                    coefficient(&mut a3, row, &w, c);
                }
            }
        }
        // Differentiation and Clifford projection are linear. Apply them
        // just once to the joined PBW output, instead of repeatedly splitting
        // coefficients that will cancel.
        from_potential_and_connection(a3, z).unwrap()
    }

    fn expected(kind: TargetSector, col: usize) -> LocalColumn {
        target_sector_complex(kind)
            .gauge
            .column_terms(col)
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
            .collect()
    }

    #[test]
    fn full_pbw_composition_matches_literal_ordinary_gauges() {
        for pair in 0..55 {
            let x = apply_map_after_gauge(&trace_compensated_b_gauge_column(pair).unwrap());
            assert_eq!(
                x.threeform_potential,
                expected(TargetSector::FourForm, pair)
            );
            assert!(x.gravitino_potential.is_empty());
            assert!(x.primitive_three.is_empty());
            assert!(x.primitive_two.is_empty());
        }
        for epsilon in 0..S {
            let x =
                apply_map_after_gauge(&trace_compensated_epsilon_gauge_column(epsilon).unwrap());
            assert_eq!(
                x.gravitino_potential,
                expected(TargetSector::RaritaSchwinger, epsilon)
            );
            assert!(x.threeform_potential.is_empty());
            assert!(x.primitive_three.is_empty());
            assert!(x.primitive_two.is_empty());
        }
        let a = trace_compensated_source_column(0).unwrap();
        assert!(!a.threeform_potential.is_empty());
        assert!(!a.gravitino_potential.is_empty());
        assert!(!a.primitive_three.is_empty());
        assert!(!a.primitive_two.is_empty());
    }

    #[test]
    fn leading_ordinary_form_lift_requires_both_nontrace_bands() {
        let pair=4;
        let mut outputs=[LocalColumn::new(),LocalColumn::new()];
        for d in 0..S {
            let db=charge_transport(&SpinForm::from([(pair*S+d,ExactQi::one())]),-1);
            for g in 0..2 {
                let (a,_)=potential_and_connection(&band(&db,2,g)).unwrap();
                let base=left_multiply_d(d,&CanonicalSuperPolynomial::scalar(ExactQi::one())).unwrap();
                for ((row,m),z) in a {
                    assert_eq!(m.exterior_spinor_mask.count_ones(),1);
                    let e=m.exterior_spinor_mask.trailing_zeros() as usize;
                    for (w,x) in left_multiply_d(e,&base).unwrap().terms {
                        coefficient(&mut outputs[g],row,&w,z.multiply(&x));
                    }
                }
            }
        }
        let keys=outputs[0].keys().chain(outputs[1].keys()).cloned().collect::<BTreeSet<_>>();
        let get=|g:usize,k:&(usize,OrderedSuperderivativeMonomial)|
            outputs[g].get(k).cloned().unwrap_or_else(ExactQi::zero);
        let mut minor=None;
        'search: for x in &keys {
            for y in &keys {
                let vals=[get(0,x),get(1,x),get(0,y),get(1,y)];
                let mut determinant=vals[0].multiply(&vals[3]);
                determinant.add_assign(&vals[1].multiply(&vals[2]).scaled(&r(-1)));
                if !determinant.is_zero() {
                    let key=|k:&(usize,OrderedSuperderivativeMonomial)|serde_json::json!({
                        "row":k.0,"D_mask":k.1.exterior_spinor_mask,
                        "p_exponents":k.1.momentum.exponents
                    });
                    let encode=|q:ExactQi|[*q.real.numer(),*q.real.denom(),
                                          *q.imaginary.numer(),*q.imaginary.denom()];
                    minor=Some(serde_json::json!({"rows":[key(x),key(y)],
                                                 "entries":vals.map(encode),
                                                 "determinant":encode(determinant)}));
                    break 'search;
                }
            }
        }
        let minor=minor.expect("independent Homs for the two non-trace bands");
        let mut joined=LocalColumn::new();
        for (g,scale) in [rr(25,28),rr(11,8)].iter().enumerate() {
            for ((row,m),v) in &outputs[g] {
                coefficient(&mut joined,*row,m,v.scaled(scale));
            }
        }
        assert_eq!(joined,expected(TargetSector::FourForm,pair));
        if let Some(out)=std::env::var_os("ADYNKRA_FK_MINIMAL_NONTRACE_GAUGE_BANDS") {
            let report=serde_json::json!({
                "schema":"11d-trace-compensated-minimal-gauge-bands-v1",
                "form_parameter_column":pair,
                "rank_of_two_single_band_responses":2,
                "unique_coefficients":[[25,28],[11,8]],
                "sharp_minor":minor,
                "scope":"Same leading A_U operator and source representation bands; not a minimum among all possible extended geometric sources."
            });
            fs::write(out,serde_json::to_vec_pretty(&report).unwrap()).unwrap();
        }
    }

    #[test]
    fn replay_null_a3_sections_against_emitted_pbw_potential() {
        let Some(path) = std::env::var_os("ADYNKRA_FK_NULL_CLIFFORD_A3_SECTION_RECEIPT") else {
            return;
        };
        let raw = fs::read(path).unwrap();
        let proof: serde_json::Value = serde_json::from_slice(&raw).unwrap();
        assert_eq!(
            proof["schema"],
            "11d-trace-compensated-null-clifford-A3-section-v1"
        );
        let read = |x: &serde_json::Value| x.as_u64().unwrap() as usize;
        let all = words().unwrap();
        let radical = (0..S)
            .filter(|&d| {
                let mut square_at_null = ExactQi::zero();
                for (m, z) in left_multiply_d(d, &all[d]).unwrap().terms {
                    assert_eq!(m.exterior_spinor_mask, 0);
                    if m.momentum.exponents[2..].iter().all(|&k| k == 0) {
                        square_at_null.add_assign(&z);
                    }
                }
                square_at_null.is_zero()
            })
            .fold(0u32, |m, d| m | (1 << d));
        assert_eq!(radical.count_ones(), 16);
        let mut covered = 0;
        for target in proof["targets"].as_array().unwrap() {
            assert_eq!(target["rational_one_D_section"], true);
            let mut seeds = BTreeMap::<usize, SpinForm>::new();
            for t in target["section_terms"].as_array().unwrap() {
                let (d, b, c, spin) = (read(&t[0]), read(&t[1][0]), read(&t[1][1]), read(&t[2]));
                assert_eq!(radical & (1 << d), 0);
                let i = form_layout(2).mask_to_index[((1 << b) | (1 << c)) as usize].unwrap();
                let q = rr(t[3].as_i64().unwrap(), t[4].as_i64().unwrap());
                add_sparse(
                    seeds.entry(d).or_default(),
                    i * S + spin,
                    ExactQi::one().scaled(&q),
                );
            }
            let mut result = LocalColumn::new();
            for (d, seed) in seeds {
                let (A, _) = potential_and_connection(&seed).unwrap();
                for ((i, m), z) in A {
                    let a = m.exterior_spinor_mask.trailing_zeros() as usize;
                    assert_eq!(m.exterior_spinor_mask.count_ones(), 1);
                    if radical & (1 << a) != 0 {
                        continue;
                    }
                    let mut mask = form_layout(3).index_to_mask[i];
                    let mut sign = 1;
                    if mask & 1 != 0 {
                        if mask & 2 != 0 {
                            continue;
                        }
                        mask ^= 3;
                        sign = -1;
                    }
                    for (w, c) in left_multiply_d(a, &all[d]).unwrap().terms {
                        if w.momentum.exponents[2..].iter().any(|&x| x != 0) {
                            continue;
                        }
                        let k = OrderedSuperderivativeMonomial {
                            exterior_spinor_mask: w.exterior_spinor_mask,
                            momentum: FormalMomentumMonomial::constant(),
                        };
                        let row = form_layout(3).mask_to_index[mask as usize].unwrap();
                        coefficient(&mut result, row, &k, z.multiply(&c).scaled(&r(sign)));
                    }
                }
            }
            let mask = target["target_A3_quotient_component"]
                .as_array()
                .unwrap()
                .iter()
                .fold(0usize, |m, a| m | (1 << read(a)));
            let row = form_layout(3).mask_to_index[mask].unwrap();
            let unit = OrderedSuperderivativeMonomial {
                exterior_spinor_mask: 0,
                momentum: FormalMomentumMonomial::constant(),
            };
            assert_eq!(result, BTreeMap::from([((row, unit), ExactQi::one())]));
            covered += 1;
        }
        assert_eq!(covered, 2);
        if let Some(out) = std::env::var_os("ADYNKRA_FK_NULL_CLIFFORD_A3_DIRECT_REPLAY") {
            let payload = serde_json::json!({
                "schema":"11d-null-A3-Clifford-section-PBW-replay-v1",
                "section_proof_sha256":format!("{:x}",Sha256::digest(raw)),
                "literal_reduced_operator_identities":covered,
                "radical_derivative_labels_zeroed":radical.count_ones()
            });
            fs::write(out, serde_json::to_vec_pretty(&payload).unwrap()).unwrap();
        }
    }

    #[test]
    fn emitted_curvature_columns_obey_the_full_corrected_descendant() {
        let mut cells = 0usize;
        let unit = |j| SpinForm::from([(j, ExactQi::one())]);
        let trace = |seed: &SpinForm| act::<false>(&act::<false>(seed, 2), 1);
        let mut selected = Vec::new();
        for col in [0, 99, 1759] {
            let t = trace(&unit(col));
            assert_eq!(t.len(), 1);
            let (&row, value) = t.first_key_value().unwrap();
            let (partner, weight) = (0..55 * S)
                .find_map(|j| {
                    if j == col || j / S == col / S {
                        return None;
                    }
                    trace(&unit(j))
                        .get(&row)
                        .map(|z| -value.real / z.real)
                        .map(|w| (j, w))
                })
                .unwrap();
            let mut source = unit(col);
            axpy(&mut source, &unit(partner), weight);
            assert!(trace(&source).is_empty());
            selected.push([col as i64, partner as i64, *weight.numer(), *weight.denom()]);
            // These two-term columns span genuine nontrace directions
            // without expanding an unrelated dense W^2 spinor component.
            let f = action(&source).unwrap().curvatures().unwrap();
            assert!(curl(&f.fourform, 4, false).unwrap().is_empty());
            assert!(curl(&f.rarita_curl, 2, true).unwrap().is_empty());
            assert!(curl(&f.primitive_descendant, 4, true).unwrap().is_empty());
            let mut lhs = LocalColumn::new();
            for ((row, m), z) in &f.fourform {
                let poly = CanonicalSuperPolynomial {
                    terms: BTreeMap::from([(m.clone(), z.clone())]),
                };
                for d in 0..S {
                    for (w, v) in left_multiply_d(d, &poly).unwrap().terms {
                        put_form(
                            &mut lhs,
                            &w,
                            charge_transport(&SpinForm::from([(row * S + d, v)]), -1),
                        );
                    }
                }
            }
            let mut rhs = f.primitive_descendant;
            for (m, v) in grade_rows(&f.rarita_curl) {
                let w = scale(act::<true>(&act::<true>(&v, 2), 3), rr(-1, 4));
                put_form(&mut rhs, &m, w);
            }
            assert_eq!(lhs, rhs);
            cells += lhs.len();
        }
        assert!(cells > 0);
        eprintln!("trace-compensated curvature map: {cells} exact reconstructed PBW coefficients");
        if let Some(out) = std::env::var_os("ADYNKRA_FK_TRACE_COMPENSATED_CURVATURE_RECEIPT") {
            let json = serde_json::json!({
              "schema":"11d-trace-compensated-emitted-curvature-map-v1",
              "all_three_gauge_derivative_compositions": "verified separately by exact literal PBW and all B coefficients",
              "selected_two_term_nontrace_source_columns":selected,
              "exact_reconstructed_PBW_coefficients":cells,
              "formal_bianchi_checks":["G4","Rarita curl","primitive correction"]
            });
            fs::write(out, serde_json::to_vec_pretty(&json).unwrap()).unwrap();
        }
    }
}
