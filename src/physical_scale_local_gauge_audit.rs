//! Coefficient-level verification of the obstruction to dropping Psi from
//! the declared source-fixed Riemann response by a local gauge change.

use super::*;

fn operator_grade(monomial: &OrderedSuperderivativeMonomial) -> usize {
    monomial.exterior_spinor_mask.count_ones() as usize
        + 2 * monomial
            .momentum
            .exponents
            .iter()
            .map(|&p| usize::from(p))
            .sum::<usize>()
}

#[test]
fn riemann_scale_cannot_have_an_algebraic_local_gauge_shift() {
    let basis = canonical_gamma_traceless_frame_basis();
    assert_eq!(basis.len(), 320);
    let mut h_coefficients = 0_u64;
    let mut h_columns_nonzero = 0;
    for vector in basis {
        let frame = LinearizedFrameSuperfields {
            h: vector
                .into_iter()
                .map(|(slot, value)| (slot, CanonicalSuperPolynomial::scalar(value)))
                .collect(),
            ..LinearizedFrameSuperfields::default()
        };
        assert_eq!(
            canonical_physical_frame_representative(&frame).unwrap(),
            frame
        );
        let mut count = 0_u64;
        visit_gauge_fixed_linearized_riemann(&frame, |term| {
            assert_eq!(operator_grade(&term.monomial), 5);
            assert_eq!(term.monomial.exterior_spinor_mask.count_ones(), 1);
            assert!(!term.coefficient.is_zero());
            count += 1;
            Ok(())
        })
        .unwrap();
        h_coefficients += count;
        h_columns_nonzero += usize::from(count != 0);
    }
    let scale = LinearizedFrameSuperfields {
        scale: CanonicalSuperPolynomial::scalar(ExactQi::one()),
        ..LinearizedFrameSuperfields::default()
    };
    let mut scale_coefficients = 0;
    let mut witness = None;
    let mut others = 0;
    visit_gauge_fixed_linearized_riemann(&scale, |term| {
        assert_eq!(operator_grade(&term.monomial), 4);
        assert_eq!(term.monomial.exterior_spinor_mask, 0);
        assert!(!term.coefficient.is_zero());
        scale_coefficients += 1;
        // The pair coordinate 0 is (0,1) in both antisymmetric slots.
        // Its timelike p_0^2 coefficient alone detects a constant shift.
        if term.component == 0 && term.monomial.momentum.exponents[0] == 2 {
            assert!(witness.replace(term.coefficient).is_none());
        } else {
            others += 1;
        }
        Ok(())
    })
    .unwrap();
    let witness = witness.expect("missing scale-only Riemann witness");
    assert_eq!(witness, ExactQi::from_integer(-2));
    assert_eq!(h_columns_nonzero, 320);
    eprintln!(
        "scale augmentation test: H columns={h_columns_nonzero} H rows={h_coefficients} grade=5; scale rows={scale_coefficients} grade=4; R0101[p0^2]={witness:?}; other_scale_rows={others}"
    );
}

#[test]
fn lowest_local_riemann_gauge_grades_force_h_and_scale_orders() {
    const V: usize = physical::VECTOR_DIMENSION;
    const S: usize = physical::SPINOR_DIMENSION;
    let curvature = &target_sector_complex(TargetSector::Graviton).curvature;
    // A constant symmetric metric has no nonzero algebraic curvature
    // kernel as a polynomial symbol of all eleven momenta. Check a
    // coordinate selector for each field using only axis momenta.
    let mut axis_rows = BTreeMap::<(usize, usize), Vec<usize>>::new();
    for field in 0..curvature.columns() {
        for (row, coefficient) in curvature.column_terms(field) {
            let powers = coefficient.monomial.exponents;
            if let Some(axis) = powers.iter().position(|&x| x == 2)
                && powers.iter().map(|&x| u32::from(x)).sum::<u32>() == 2
            {
                axis_rows.entry((axis, row)).or_default().push(field);
            }
        }
    }
    let isolated = axis_rows
        .values()
        .filter_map(|v| (v.len() == 1).then_some(v[0]))
        .collect::<BTreeSet<_>>();
    assert_eq!(isolated, (0..66).collect::<BTreeSet<_>>());

    let gammas = crate::eleven_dimensional_majorana::real_gamma_matrices();
    let charge = crate::eleven_dimensional_majorana::real_charge_conjugation();
    let frame = physical::eq25_dh_to_bosonic_frame_operator();
    let mut diagonal_cells = 0;
    for a in 0..V {
        let eta = if a == 0 { -1 } else { 1 };
        for d in 0..S {
            for b in 0..S {
                let value: i64 = (0..S)
                    .map(|s| eta * i64::from(gammas[a][d][s]) * i64::from(charge[s][b]))
                    .sum();
                let col = (d * S + b) * V + a;
                let observed = frame.columns[col].iter().find(|v| v.row == a * V + a);
                let expected = ExactQi::from_rational(value, 16).times_i();
                assert_eq!(
                    observed
                        .map(|v| v.coefficient.clone())
                        .unwrap_or_else(ExactQi::zero),
                    expected
                );
                diagonal_cells += 1;
            }
        }
    }

    // With C^-1=-C, the conformal H diagonal solution is
    // H^a = C^-1 Gamma^a t. Its literal gamma trace is -9 C^-1 t,
    // so no nonzero t is compatible with the canonical H_hat domain.
    let mut conformal_trace = vec![vec![0_i64; S]; S];
    for a in 0..V {
        let eta = if a == 0 { -1 } else { 1 };
        for i in 0..S {
            for j in 0..S {
                let ga2: i64 = (0..S)
                    .map(|s| i64::from(gammas[a][i][s]) * i64::from(gammas[a][s][j]))
                    .sum();
                assert_eq!(ga2 * eta, i64::from(i == j));
                for b in 0..S {
                    let left = eta * i64::from(gammas[a][i][b]);
                    if left == 0 {
                        continue;
                    }
                    for s in 0..S {
                        conformal_trace[i][j] -=
                            left * i64::from(charge[b][s]) * i64::from(gammas[a][s][j]);
                    }
                }
                let c2: i64 = (0..S)
                    .map(|s| i64::from(charge[i][s]) * i64::from(charge[s][j]))
                    .sum();
                assert_eq!(c2, -i64::from(i == j));
            }
        }
    }
    for i in 0..S {
        for j in 0..S {
            assert_eq!(conformal_trace[i][j], 9 * i64::from(charge[i][j]));
        }
    }
    eprintln!(
        "local gauge order test: isolated metric coordinates={}; diagonal frame cells={diagonal_cells}; conformal gamma-trace multiplier=-9 on C_inverse (rank 32)",
        isolated.len()
    );
}

#[test]
fn first_momentum_metric_kernel_is_exactly_the_eleven_diffeomorphisms() {
    const P: u64 = 1073741783;
    const V: usize = physical::VECTOR_DIMENSION;
    let target = target_sector_complex(TargetSector::Graviton);
    let curvature = &target.curvature;
    let gauge = &target.gauge;
    assert!(curvature.multiply(gauge).is_zero());
    assert_eq!((curvature.columns(), gauge.columns()), (66, 11));
    for axis in 0..V {
        let diagonal = axis * V - axis * axis.saturating_sub(1) / 2;
        let terms = gauge.coefficient_terms(diagonal, axis);
        assert!(terms.iter().any(|x| x.monomial.exponents[axis] == 1
            && (x.real_numerator != 0 || x.imaginary_numerator != 0)));
        for other in (0..V).filter(|&b| b != axis) {
            assert!(gauge.coefficient_terms(diagonal, other).is_empty());
        }
    }

    // Expand the actual filed Riemann operator on every metric monomial
    // p_a h_bc. Entries are exact rational numbers with good denominators.
    // A nonzero modular minor gives a characteristic-zero lower bound;
    // the independent gauge vectors above give the matching upper bound.
    let power = |mut a: u64, mut n: u64| {
        let mut v = 1;
        while n != 0 {
            if n & 1 != 0 {
                v = v * a % P;
            }
            a = a * a % P;
            n >>= 1;
        }
        v
    };
    let mut rows = BTreeMap::<(usize, MomentumMonomial), BTreeMap<usize, u64>>::new();
    let mut contributions = 0_usize;
    for metric in 0..66 {
        for (output, coefficient) in curvature.column_terms(metric) {
            assert_eq!(coefficient.imaginary_numerator, 0);
            let n = coefficient.real_numerator.rem_euclid(P as i64) as u64;
            let d = coefficient.real_denominator.rem_euclid(P as i64) as u64;
            assert_ne!(d, 0);
            let c = n * power(d, P - 2) % P;
            for axis in 0..V {
                let mut p3 = coefficient.monomial.clone();
                p3.exponents[axis] = p3.exponents[axis].checked_add(1).unwrap();
                let col = metric * V + axis;
                let row = rows.entry((output, p3)).or_default();
                let term = row.entry(col).or_default();
                *term = (*term + c) % P;
                contributions += 1;
            }
        }
    }
    let count = rows.len();
    let mut echelon = BTreeMap::<usize, BTreeMap<usize, u64>>::new();
    for mut row in rows.into_values() {
        row.retain(|_, v| *v != 0);
        while let Some((&leading, &value)) = row.first_key_value() {
            if let Some(pivot) = echelon.get(&leading) {
                for (&col, &v) in pivot {
                    let current = row.get(&col).copied().unwrap_or(0);
                    let next = (current + (P - value) * v % P) % P;
                    if next == 0 {
                        row.remove(&col);
                    } else {
                        row.insert(col, next);
                    }
                }
            } else {
                let inverse = power(value, P - 2);
                for v in row.values_mut() {
                    *v = *v * inverse % P;
                }
                echelon.insert(leading, row);
                break;
            }
        }
    }
    assert_eq!(echelon.len(), 715);
    eprintln!(
        "first-momentum metric gauge: {count} symbolic rows, 726 columns, {contributions} contributions, exact rank 715, kernel 11"
    );
}
