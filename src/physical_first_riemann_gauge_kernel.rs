//! Associated-graded local kernel for the declared Eq. (25) Riemann block.
//! The inputs include all derivative coefficients, not just vector-parameter
//! lifts. The metric gradient registers an independent constant parameter.

use super::*;

#[path = "physical_first_gravitino_gauge_restriction.rs"]
mod gravitino_restriction;
#[path = "physical_first_hook_gauge_restriction.rs"]
mod hook_restriction;

const V: usize = 11;
const S: usize = 32;
const WEDGE: usize = S * (S - 1) / 2;
const MONOMIALS: usize = WEDGE + V;
const H: usize = 320 * S;
const COLS: usize = H + MONOMIALS + V;
type SparseRow = BTreeMap<usize, i64>;

fn pair(a: usize, b: usize, width: usize) -> usize {
    let (a, b) = (a.min(b), a.max(b));
    a * width - a * a.saturating_sub(1) / 2 + b - a
}

fn id_monomial(m: &OrderedSuperderivativeMonomial) -> usize {
    if m.exterior_spinor_mask == 0 {
        let axis = m.momentum.exponents.iter().position(|&p| p == 1).unwrap();
        assert_eq!(
            m.momentum
                .exponents
                .iter()
                .map(|&v| u32::from(v))
                .sum::<u32>(),
            1
        );
        WEDGE + axis
    } else {
        assert_eq!(m.exterior_spinor_mask.count_ones(), 2);
        assert!(m.momentum.exponents.iter().all(|&p| p == 0));
        let a = m.exterior_spinor_mask.trailing_zeros() as usize;
        let b = (31 - m.exterior_spinor_mask.leading_zeros()) as usize;
        pair(a, b - 1, S - 1)
    }
}

fn add(rows: &mut [SparseRow], metric: usize, monomial: usize, col: usize, value: i64) {
    if value == 0 {
        return;
    }
    let row = &mut rows[metric * MONOMIALS + monomial];
    let entry = row.entry(col).or_default();
    *entry += value;
    if *entry == 0 {
        row.remove(&col);
    }
}

fn grade_six_matrix() -> Vec<SparseRow> {
    grade_six_matrix_for_basis(canonical_gamma_traceless_frame_basis())
}

fn dual_typed_h_basis() -> Vec<BTreeMap<usize, ExactQi>> {
    let base = canonical_gamma_traceless_frame_basis();
    let c = crate::eleven_dimensional_majorana::real_charge_conjugation();
    let mut states = Vec::with_capacity(320);
    for v in 1..V {
        for s in 0..S {
            let (t, w) = (0..S)
                .filter_map(|q| (c[q][s] != 0).then_some((q, -i64::from(c[q][s]))))
                .next()
                .unwrap();
            let source = &base[(v - 1) * S + t];
            let mut out = BTreeMap::new();
            for (&slot, value) in source {
                for q in 0..S {
                    let a = i64::from(c[q][slot / V]) * w;
                    if a != 0 {
                        assert!(
                            out.insert(
                                q * V + slot % V,
                                value.scaled(&num_rational::Ratio::from_integer(a))
                            )
                            .is_none()
                        );
                    }
                }
            }
            assert_eq!(out[&(s * V + v)], ExactQi::one());
            assert_eq!(out.len(), 2);
            states.push(out);
        }
    }
    states
}

fn grade_six_matrix_for_basis(basis: Vec<BTreeMap<usize, ExactQi>>) -> Vec<SparseRow> {
    let mut rows = vec![SparseRow::new(); 66 * MONOMIALS];
    let operator = physical::eq25_dh_to_bosonic_frame_operator();
    // Lift once in the actual ordered Clifford normal form. The x32 scale
    // clears the spinor-frame normalization and the diagonal bracket half.
    let products = (0..S)
        .map(|a| {
            (0..S)
                .map(|b| {
                    let d = left_multiply_d(b, &CanonicalSuperPolynomial::scalar(ExactQi::one()))
                        .unwrap();
                    let ab = left_multiply_d(a, &d).unwrap();
                    ab.terms
                        .into_iter()
                        .map(|(m, value)| (id_monomial(&m), value))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    for (h, vector) in basis.into_iter().enumerate() {
        for c in 0..S {
            let col = h * S + c;
            for (&raw, basis_value) in &vector {
                let (b, v) = (raw / V, raw % V);
                for d in 0..S {
                    let frame_col = (d * S + b) * V + v;
                    for frame in &operator.columns[frame_col] {
                        let (a, out) = (frame.row / V, frame.row % V);
                        assert_eq!(out, v);
                        let factor =
                            i64::from(if v == 0 { 1 } else { -1 }) * if a == v { 2 } else { 1 };
                        let metric = pair(a, v, V);
                        for (monomial, product) in &products[d][c] {
                            let mut cell = multiply_exact_qi_by_public(
                                basis_value,
                                &ExactPolynomialCoefficient {
                                    monomial: MomentumMonomial::constant(),
                                    real_numerator: *frame.coefficient.real.numer(),
                                    real_denominator: *frame.coefficient.real.denom(),
                                    imaginary_numerator: *frame.coefficient.imaginary.numer(),
                                    imaginary_denominator: *frame.coefficient.imaginary.denom(),
                                },
                            );
                            // Multiplication by product is explicit, rather
                            // than replacing ordered PBW with a wedge guess.
                            cell = ExactQi {
                                real: cell.real.clone() * product.real.clone()
                                    - cell.imaginary.clone() * product.imaginary.clone(),
                                imaginary: cell.real * product.imaginary.clone()
                                    + cell.imaginary * product.real.clone(),
                            }
                            .scaled(&num_rational::Ratio::from_integer(32 * factor));
                            let value = if *monomial < WEDGE {
                                assert_eq!(*cell.real.numer(), 0);
                                cell.imaginary
                            } else {
                                assert_eq!(*cell.imaginary.numer(), 0);
                                cell.real
                            };
                            assert_eq!(*value.denom(), 1);
                            add(&mut rows, metric, *monomial, col, *value.numer());
                        }
                    }
                }
            }
        }
    }
    for a in 0..V {
        let eta = if a == 0 { -1 } else { 1 };
        for m in 0..MONOMIALS {
            // Use i times the real register for the wedge part of Psi;
            // the momentum part is real. This is an invertible rescaling.
            add(&mut rows, pair(a, a, V), m, H + m, -64 * eta);
        }
    }
    let target_gradient = &target_sector_complex(TargetSector::Graviton).gauge;
    for v in 0..V {
        for (metric, coefficient) in target_gradient.column_terms(v) {
            let powers = coefficient.monomial.exponents;
            let axis = powers.iter().position(|&x| x == 1).unwrap();
            assert_eq!(powers.iter().map(|&x| u32::from(x)).sum::<u32>(), 1);
            assert_eq!(coefficient.imaginary_numerator, 0);
            let scaled = -32 * coefficient.real_numerator;
            assert_eq!(scaled % coefficient.real_denominator, 0);
            add(
                &mut rows,
                metric,
                WEDGE + axis,
                H + MONOMIALS + v,
                scaled / coefficient.real_denominator,
            );
        }
    }
    rows
}

fn echelon(rows: &[SparseRow], p: u64) -> BTreeMap<usize, BTreeMap<usize, u64>> {
    let mut pivots: BTreeMap<usize, BTreeMap<usize, u64>> = BTreeMap::new();
    for original in rows {
        let mut row = original
            .iter()
            .filter_map(|(&c, &v)| {
                let v = v.rem_euclid(p as i64) as u64;
                (v != 0).then_some((c, v))
            })
            .collect::<BTreeMap<_, _>>();
        while let Some((&pivot, &coefficient)) = row.first_key_value() {
            if let Some(above) = pivots.get(&pivot) {
                for (&c, &v) in above {
                    let n = (row.get(&c).copied().unwrap_or(0) + (p - coefficient) * v % p) % p;
                    if n == 0 {
                        row.remove(&c);
                    } else {
                        row.insert(c, n);
                    }
                }
            } else {
                let mut n = p - 2;
                let mut g = coefficient;
                let mut inv = 1;
                while n != 0 {
                    if n & 1 != 0 {
                        inv = inv * g % p;
                    }
                    g = g * g % p;
                    n >>= 1;
                }
                for v in row.values_mut() {
                    *v = *v * inv % p;
                }
                pivots.insert(pivot, row);
                break;
            }
        }
    }
    pivots
}

fn recover_rational(value: u64, prime: u64) -> Option<num_rational::BigRational> {
    const BOUND: i64 = 20_000;
    if value == 0 {
        return Some(num_rational::BigRational::from_integer(0.into()));
    }
    let (mut r0, mut r1) = (prime as i64, value as i64);
    let (mut t0, mut t1) = (0_i64, 1_i64);
    while r1 > BOUND {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    if t1 == 0
        || t1.abs() > BOUND
        || (i128::from(t1) * i128::from(value) - i128::from(r1)).rem_euclid(i128::from(prime)) != 0
    {
        return None;
    }
    Some(num_rational::BigRational::new(r1.into(), t1.into()))
}

#[test]
fn grade_six_matrix_matches_literal_metric_for_all_vector_trials() {
    use num_rational::Ratio;
    let matrix = grade_six_matrix();
    let mut metrics = Vec::new();
    let mut curvatures = Vec::new();
    for axis in 0..V {
        let unit = CanonicalSuperPolynomial::scalar(ExactQi::one());
        let raw = LinearizedFrameSuperfields {
            h: (0..S)
                .map(|a| (a * V + axis, left_multiply_d(a, &unit).unwrap()))
                .collect(),
            ..LinearizedFrameSuperfields::default()
        };
        let mut projected = canonical_physical_frame_representative(&raw).unwrap();
        projected.scale = unit
            .multiply_momentum(axis)
            .unwrap()
            .scaled(&ExactQi::from_rational(if axis == 0 { -1 } else { 1 }, 11));

        let mut source = BTreeMap::<usize, Ratio<i64>>::new();
        for (&slot, polynomial) in &projected.h {
            let (h, b) = (slot / V, slot % V);
            if b == 0 {
                continue;
            }
            for (m, x) in &polynomial.terms {
                assert_eq!(m.exterior_spinor_mask.count_ones(), 1);
                assert_eq!(*x.imaginary.numer(), 0);
                let d = m.exterior_spinor_mask.trailing_zeros() as usize;
                source.insert((b - 1) * S * S + h * S + d, x.real);
            }
        }
        for (m, x) in &projected.scale.terms {
            assert_eq!(*x.imaginary.numer(), 0);
            source.insert(H + id_monomial(m), x.real);
        }

        let frame = eq25_bosonic_frame_polynomials(&projected).unwrap();
        let actual = symmetric_metric_polynomials_from_inverse_frame(&frame);
        let mut exact = vec![Ratio::from_integer(0); 66 * MONOMIALS];
        for (&f, p) in &actual {
            for (m, v) in &p.terms {
                let k = id_monomial(m);
                let x = if k < WEDGE {
                    assert_eq!(*v.real.numer(), 0);
                    v.imaginary
                } else {
                    assert_eq!(*v.imaginary.numer(), 0);
                    v.real
                };
                exact[f * MONOMIALS + k] = x * Ratio::from_integer(32);
            }
        }
        for (expected, row) in exact.into_iter().zip(&matrix) {
            let predicted = row
                .iter()
                .filter_map(|(&col, &v)| source.get(&col).map(|c| *c * Ratio::from_integer(v)))
                .sum::<Ratio<i64>>();
            assert_eq!(predicted, expected, "vector parameter {axis}");
        }
        metrics.push(actual.values().map(|v| v.terms.len()).sum::<usize>());
        curvatures.push(riemann_from_metric_polynomials(&actual).unwrap().len());
        // The frozen time trial is a nonzero ordinary metric gradient.
        // Including it exactly catches a missing second term on h_00.
        if axis == 0 {
            let metric_gauge = &target_sector_complex(TargetSector::Graviton).gauge;
            let diagonal = actual[&0].terms.values().next().unwrap().real;
            let gauge_diagonal = &metric_gauge.coefficient_terms(0, 0)[0];
            let scale = diagonal
                / Ratio::new(
                    gauge_diagonal.real_numerator,
                    gauge_diagonal.real_denominator,
                );
            assert_ne!(*scale.numer(), 0);
            source.insert(H + MONOMIALS, scale);
            assert!(matrix.iter().all(|row| {
                let v = row
                    .iter()
                    .filter_map(|(&col, &f)| source.get(&col).map(|c| *c * Ratio::from_integer(f)))
                    .sum::<Ratio<i64>>();
                *v.numer() == 0
            }));
        }
    }
    eprintln!(
        "literal vector gauge test: metric term counts={metrics:?}, curvature term counts={curvatures:?}"
    );
}

#[test]
fn first_local_riemann_gauge_kernel_is_full_coefficientwise() {
    certify_first_riemann_kernel(
        grade_six_matrix(),
        "11d-source-fixed-riemann-leading-local-kernel-v1",
        std::env::var_os("ADYNKRA_FK_FIRST_GAUGE_KERNEL_JSON"),
    );
}

#[test]
fn first_local_dual_typed_riemann_kernel_is_full_coefficientwise() {
    certify_first_riemann_kernel(
        grade_six_matrix_for_basis(dual_typed_h_basis()),
        "11d-dual-typed-riemann-leading-local-kernel-v1",
        std::env::var_os("ADYNKRA_FK_DUAL_FIRST_GAUGE_KERNEL_JSON"),
    );
}

fn certify_first_riemann_kernel(
    matrix: Vec<SparseRow>,
    schema: &str,
    out: Option<std::ffi::OsString>,
) {
    const P: u64 = 1073741783;
    let mut transpose = vec![Vec::<(usize, i64)>::new(); COLS];
    for (i, row) in matrix.iter().enumerate() {
        for (&j, &a) in row {
            transpose[j].push((i, a));
        }
    }
    let pivots = echelon(&matrix, P);
    let free = (0..COLS)
        .filter(|c| !pivots.contains_key(c))
        .collect::<Vec<_>>();
    let mut lifted = Vec::new();
    let mut gradients = Vec::new();
    for &root in &free {
        let mut s = vec![0_u64; COLS];
        s[root] = 1;
        for (&col, row) in pivots.iter().rev() {
            let total = row
                .iter()
                .skip(1)
                .fold(0, |sum, (&k, &v)| (sum + v * s[k] % P) % P);
            s[col] = (P - total) % P;
        }
        let Some(rational) = s
            .iter()
            .map(|&x| recover_rational(x, P))
            .collect::<Option<Vec<_>>>()
        else {
            continue;
        };
        let mut sparse = BTreeMap::new();
        for (i, v) in rational.iter().enumerate() {
            if v.numer().sign() != num_bigint::Sign::NoSign {
                sparse.insert(i, v);
            }
        }
        // Check the original integer system, not just the modular
        // echelon. Traverse the selected source columns once to avoid
        // rescanning every zero register in all 33,462 constraint rows.
        let mut residual = BTreeMap::<usize, num_rational::BigRational>::new();
        for (&j, z) in &sparse {
            for &(i, a) in &transpose[j] {
                let entry = residual.entry(i).or_default();
                *entry += *z * num_bigint::BigInt::from(a);
                if entry.numer().sign() == num_bigint::Sign::NoSign {
                    residual.remove(&i);
                }
            }
        }
        let valid = residual.is_empty();
        if !valid {
            continue;
        }
        for &col in &free {
            let expected = num_rational::BigRational::from_integer(i64::from(col == root).into());
            assert_eq!(rational[col], expected);
        }
        gradients.push(
            s[H + MONOMIALS..]
                .iter()
                .enumerate()
                .filter_map(|(i, &v)| (v != 0).then_some((i, v as i64)))
                .collect::<SparseRow>(),
        );
        lifted.push(
            sparse
                .into_iter()
                .map(|(i, v)| (i, v.numer().to_string(), v.denom().to_string()))
                .collect::<Vec<_>>(),
        );
    }
    eprintln!(
        "leading Riemann gauge: rows={} cols={COLS} nz={} modular_rank={} free={} exact_rational_lifts={} gradient_rank_lower_bound={}",
        matrix.len(),
        matrix.iter().map(SparseRow::len).sum::<usize>(),
        pivots.len(),
        free.len(),
        lifted.len(),
        echelon(&gradients, P).len()
    );
    assert_eq!(
        lifted.len(),
        free.len(),
        "failed to lift the whole modular kernel"
    );
    if let Some(path) = out {
        let report = serde_json::json!({
            "schema":schema,
            "rows":matrix.len(), "columns":COLS, "modular_prime":P, "exact_rank":pivots.len(),
            "kernel_dimension":lifted.len(), "free_ordinals":free,
            "gradient_rank_lower_bound":echelon(&gradients,P).len(),
            "column_layout":{"h_derivative":[0,H], "psi_wedge_imaginary_scaled":[H,H+WEDGE],
                "psi_momentum":[H+WEDGE,H+MONOMIALS], "metric_gradient":[H+MONOMIALS,COLS]},
            "free_unit_kernel_basis_num_den":lifted,
        });
        std::fs::write(path, serde_json::to_vec_pretty(&report).unwrap()).unwrap();
    }
}

#[path = "physical_first_gauge_boost_audit.rs"]
#[cfg(test)]
mod boost_audit;

#[test]
fn dual_typed_lowest_riemann_gauge_weights_cannot_shift_the_source() {
    let mut rows = vec![SparseRow::new(); 66 * S];
    let op = physical::eq25_dh_to_bosonic_frame_operator();
    for (h, b) in dual_typed_h_basis().iter().enumerate() {
        for (&slot, x) in b {
            assert_eq!(*x.imaginary.numer(), 0);
            for d in 0..S {
                for m in &op.columns[d * S * V + slot] {
                    let a = m.row / V;
                    let v = m.row % V;
                    assert_eq!(v, slot % V);
                    assert_eq!(*m.coefficient.real.numer(), 0);
                    let sign = if v == 0 { 1 } else { -1 };
                    let diag = if a == v { 2 } else { 1 };
                    let coeff = m.coefficient.imaginary * x.real * 32 * sign * diag;
                    assert_eq!(*coeff.denom(), 1);
                    let row = &mut rows[pair(a, v, V) * S + d];
                    *row.entry(h).or_default() += *coeff.numer();
                }
            }
        }
    }
    for a in 0..V {
        for d in 0..S {
            // Use i times the independent scale D coefficient to match the
            // H branch; this is only a nonsingular column rescaling.
            rows[pair(a, a, V) * S + d].insert(320 + d, if a == 0 { 64 } else { -64 });
        }
    }
    for r in &mut rows {
        r.retain(|_, a| *a != 0);
    }
    let p = 1073741783;
    let r = echelon(&rows, p).len();
    assert_eq!(r, 352);
    eprintln!(
        "dual-typed first Riemann grade: 320 constant H plus 32 D Psi registers, exact rank {r}"
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_DUAL_LOWEST_RIEMANN_GRADE_RECEIPT") {
        let report = serde_json::json!({
            "schema":"11d-dual-typed-initial-riemann-gauge-grade-rank-v1",
            "columns":352,"rows":rows.len(),"prime":p,"exact_rank":r,
            "scope":"At momentum-free metric degree one, each exterior spinor coefficient is a constant-metric symbol. Coordinate-axis Riemann injectivity lifts the rank to the Riemann requirement. No algebraic H shift and no weight-one scale shift can preserve the typed Riemann block.",
        });
        fs::write(out, serde_json::to_vec_pretty(&report).unwrap()).unwrap();
    }
}
