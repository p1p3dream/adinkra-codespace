//! Independent bosonic Clifford parent for the undressed gravitino gauge.
use super::*;
use crate::eleven_dimensional_superderivative_normal_form::{
    CanonicalSuperPolynomial, FormalMomentumMonomial, OrderedSuperderivativeMonomial,
    left_multiply_d,
};
use crate::eleven_dimensional_target_equation_complex::{TargetSector, target_sector_complex};
type Formal = BTreeMap<(usize, OrderedSuperderivativeMonomial), ExactQi>;

fn gamma_charge() -> Vec<Vec<(usize, i64)>> {
    let c = real_charge();
    (0..V)
        .map(|a| {
            (0..S)
                .map(|b| {
                    let p = (0..S).find(|&x| c[x][b] != 0).unwrap();
                    let (row, x) = gamma_columns()[a][p];
                    (row, x * i64::from(c[p][b]) * lorentz_sign(a))
                })
                .collect()
        })
        .collect()
}

fn products() -> Vec<Vec<CanonicalSuperPolynomial>> {
    let one = CanonicalSuperPolynomial::scalar(ExactQi::one());
    let first = (0..S)
        .map(|a| left_multiply_d(a, &one).unwrap())
        .collect::<Vec<_>>();
    (0..S)
        .map(|d| {
            (0..S)
                .map(|e| left_multiply_d(d, &first[e]).unwrap())
                .collect()
        })
        .collect()
}

fn add(out: &mut Formal, row: usize, poly: &CanonicalSuperPolynomial, scale: &ExactQi) {
    for (m, z) in &poly.terms {
        let k = (row, m.clone());
        let entry = out.entry(k.clone()).or_insert_with(ExactQi::zero);
        entry.add_assign(&scale.multiply(z));
        if entry.is_zero() {
            out.remove(&k);
        }
    }
}

fn gamma_word(mask: u16, mut c: usize) -> (usize, i64) {
    let mut q = 1;
    for a in (0..V).rev().filter(|&a| mask & (1u16 << a) != 0) {
        let (row, v) = gamma_columns()[a][c];
        c = row;
        q *= v;
    }
    (c, q)
}

fn word_responses(
    epsilon: usize,
    words: &[Vec<(usize, i64)>],
    g: &[Vec<(usize, i64)>],
    p: &[Vec<CanonicalSuperPolynomial>],
) -> Formal {
    let mut out = Formal::new();
    for gamma in words {
        let c = gamma.iter().position(|&(a, _)| a == epsilon).unwrap();
        let s = gamma[c].1;
        for a in 0..V {
            for (column, &(beta, r)) in gamma.iter().enumerate() {
                let (d, coef) = g[a][column];
                add(
                    &mut out,
                    a * S + beta,
                    &p[d][c],
                    &ExactQi::i().scaled(&rr(s * r * coef, 512)),
                );
            }
        }
    }
    out
}

fn literal(target_col: usize) -> Formal {
    target_sector_complex(TargetSector::RaritaSchwinger)
        .gauge
        .column_terms(target_col)
        .into_iter()
        .map(|(row, x)| {
            let m = OrderedSuperderivativeMonomial {
                exterior_spinor_mask: 0,
                momentum: FormalMomentumMonomial {
                    exponents: x.monomial.exponents.map(u16::from),
                },
            };
            (
                (row, m),
                ExactQi {
                    real: rr(x.real_numerator, x.real_denominator),
                    imaginary: rr(x.imaginary_numerator, x.imaginary_denominator),
                },
            )
        })
        .collect()
}

fn rref(rows: &mut [[Ratio<i64>; 7]], allowed: &[usize]) -> Vec<usize> {
    let mut pivots = Vec::new();
    for &c in allowed {
        let next = pivots.len();
        let Some(j) = (next..rows.len()).find(|&j| *rows[j][c].numer() != 0) else {
            continue;
        };
        rows.swap(next, j);
        let a = rows[next][c];
        for x in &mut rows[next] {
            *x /= a;
        }
        let z = rows[next];
        for (j, r) in rows.iter_mut().enumerate() {
            if j == next {
                continue;
            }
            let a = r[c];
            if *a.numer() == 0 {
                continue;
            }
            for (x, y) in r.iter_mut().zip(z) {
                *x -= a * y;
            }
        }
        pivots.push(c);
    }
    pivots
}

fn merge(maps: &[Formal], q: [Ratio<i64>; 6]) -> Formal {
    let mut out = Formal::new();
    for (z, col) in q.into_iter().zip(maps) {
        for (k, v) in col {
            let x = out.entry(k.clone()).or_insert_with(ExactQi::zero);
            x.add_assign(&v.scaled(&z));
            if x.is_zero() {
                out.remove(k);
            }
        }
    }
    out
}

#[test]
fn projected_bosonic_clifford_parent_lifts_undressed_rarita_gauge() {
    // Y^beta{}_c is a fundamental-spinor endomorphism. The arbitrary
    // derivative spinor c transforms in the dual, exactly as D.
    let g = gamma_charge();
    let p = products();
    for epsilon in 0..S {
        let mut raw = Formal::new();
        for a in 0..V {
            for c in 0..S {
                let (d, z) = g[a][c];
                add(
                    &mut raw,
                    a * S + epsilon,
                    &p[d][c],
                    &ExactQi::i().scaled(&rr(z, 16)),
                );
            }
        }
        assert_eq!(
            raw,
            literal(epsilon),
            "unprojected derivative sign mismatch {epsilon}"
        );
    }
    let dims = [1, 11, 55, 165, 330, 462];
    let bank = (0..=5)
        .map(|k| {
            form_layout(k)
                .index_to_mask
                .iter()
                .map(|&m| (0..S).map(|c| gamma_word(m, c)).collect::<Vec<_>>())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    assert_eq!(bank.iter().map(Vec::len).collect::<Vec<_>>(), dims);
    let maps = bank
        .iter()
        .map(|b| word_responses(0, b, &g, &p))
        .collect::<Vec<_>>();
    let expected = literal(0);
    assert_eq!(merge(&maps, [r(1); 6]), expected);
    let keys = maps
        .iter()
        .flat_map(Formal::keys)
        .chain(expected.keys())
        .cloned()
        .collect::<BTreeSet<_>>();
    let mut equations = keys
        .iter()
        .map(|key| {
            let exterior = key.1.exterior_spinor_mask != 0;
            let get = |x: &Formal| {
                x.get(key).map_or(r(0), |z| {
                    if exterior {
                        assert_eq!(z.real, r(0));
                        z.imaginary
                    } else {
                        assert_eq!(z.imaginary, r(0));
                        z.real
                    }
                })
            };
            std::array::from_fn(|i| if i < 6 { get(&maps[i]) } else { get(&expected) })
        })
        .collect::<Vec<[Ratio<i64>; 7]>>();
    let all_pivots = rref(&mut equations, &[0, 1, 2, 3, 4, 5, 6]);
    assert!(!all_pivots.contains(&6));
    let rank = all_pivots.len();
    equations.truncate(rank);
    let mut answers = Vec::new();
    for subset in 1..64 {
        let allowed = (0..6)
            .filter(|&j| subset & (1 << j) != 0)
            .collect::<Vec<_>>();
        let mut small = equations.clone();
        for row in &mut small {
            for i in 0..6 {
                if !allowed.contains(&i) {
                    row[i] = r(0);
                }
            }
        }
        let pivots = rref(&mut small, &allowed);
        if small
            .iter()
            .any(|r| r[..6].iter().all(|x| *x.numer() == 0) && *r[6].numer() != 0)
        {
            continue;
        }
        let mut x = [r(0); 6];
        for (j, &k) in pivots.iter().enumerate() {
            x[k] = small[j][6];
        }
        assert_eq!(merge(&maps, x), expected);
        let dim = (0..6)
            .filter(|&j| *x[j].numer() != 0)
            .map(|j| dims[j])
            .sum::<usize>();
        if !answers.iter().any(|(_, q)| *q == x) {
            answers.push((dim, x));
        }
    }
    answers.sort_unstable();
    let (smallest, chosen) = answers[0];
    for epsilon in [1, 7, 16, 31] {
        let mut x = vec![Formal::new(); 6];
        for k in 0..6 {
            if *chosen[k].numer() != 0 {
                x[k] = word_responses(epsilon, &bank[k], &g, &p);
            }
        }
        assert_eq!(merge(&x, chosen), literal(epsilon));
    }
    eprintln!(
        "bosonic End(S) Rarita lift: gauge affine rank {rank}, minimal projected source {smallest}, coefficients {chosen:?}"
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_BOSONIC_RARITA_SOURCE_RECEIPT") {
        let d = serde_json::json!({
            "schema":"11d-alternate-clifford-bosonic-rarita-gauge-lift-v1",
            "source":"Y^beta_c in the fundamental-spinor endomorphism, projected to the displayed inequivalent Lorentz form ranks.",
            "potential_map":"psi_a^beta = (i/16) (Gamma_a C)^{dc} D_d Y^beta_c",
            "lift":"Y^beta_c = weighted form-rank projection of D_c epsilon^beta",
            "form_dimensions_in_order":dims,"exact_affine_rank_on_projector_coefficients":rank,
            "all_unprojected_gauge_columns_verified":32,
            "selected_projected_gauge_column_controls":[0,1,7,16,31],
            "minimum_source_dimension_in_tested_projector_ansatz":smallest,
            "normalized_projector_coefficients":chosen.map(|x|[*x.numer(),*x.denom()]),
            "independent_canonical_supported_solutions":answers.len(),
            "scope":"Undressed Rarita gauge on a separate parent. Equivariance propagates the nonzero spinor test through the irreducible input representation. No physical descendant or source supersymmetry quotient certification.",
        });
        fs::write(out, serde_json::to_vec_pretty(&d).unwrap()).unwrap();
    }
}

#[test]
fn triangular_twoform_and_spinor_lifts_join_at_the_strict_target() {
    // Independently assemble the undressed target spinor gradients from
    // the physical polynomial matrix, not from the Clifford split.
    let mut gradients = vec![vec![SpinForm::new(); V]; S];
    for (epsilon, entries) in gradients.iter_mut().enumerate() {
        for ((row, monomial), z) in literal(epsilon) {
            assert_eq!(monomial.exterior_spinor_mask, 0);
            let power = monomial.momentum.exponents;
            assert_eq!(power.iter().copied().sum::<u16>(), 1);
            let axis = power.iter().position(|&n| n == 1).unwrap();
            assert!(entries[axis].insert(row, z).is_none());
        }
    }
    // The split is linear. Precompute its response to every basis vector
    // of the trace spinor, then cover all (B,D,p) inputs by joining these
    // exact basis responses rather than repeating the projectors.
    let extracted = (0..S)
        .map(|epsilon| {
            let seed = SpinForm::from([(epsilon, ExactQi::one())]);
            let w2 = act::<true>(&act::<true>(&seed, 0), 1);
            (0..V)
                .map(|axis| {
                    let split = split_three_form_potential(&momentum_wedge(&w2, 2, axis));
                    assert!(split.primitive_two.is_empty() && split.primitive_three.is_empty());
                    split.gravitino_potential
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut count = 0;
    let mut nonzero = 0;
    let mut changed_sign_rejected = 0;
    for pair in 0..55 {
        for d in 0..S {
            let db = charge_transport(&SpinForm::from([(pair * S + d, ExactQi::one())]), -1);
            let mut subtracted = db.clone();
            axpy(&mut subtracted, &band(&db, 2, 0), r(-1));
            axpy(&mut subtracted, &band(&db, 2, 1), r(-1));
            let chi = scale(act::<false>(&act::<false>(&subtracted, 2), 1), rr(1, 220));
            assert_eq!(subtracted, act::<true>(&act::<true>(&chi, 0), 1));
            for a in 0..V {
                let mut potential = SpinForm::new();
                let mut correction = SpinForm::new();
                for (&epsilon, coefficient) in &chi {
                    for (&row, amplitude) in &extracted[epsilon][a] {
                        add_sparse(&mut potential, row, coefficient.multiply(amplitude));
                    }
                    for (&row, gradient) in &gradients[epsilon][a] {
                        add_sparse(&mut correction, row, coefficient.multiply(gradient));
                    }
                }
                if !potential.is_empty() {
                    nonzero += 1;
                    let mut mutated = potential.clone();
                    axpy(&mut mutated, &correction, r(-4));
                    assert!(!mutated.is_empty());
                    changed_sign_rejected += 1;
                }
                axpy(&mut potential, &correction, r(4));
                assert!(
                    potential.is_empty(),
                    "wrong joined gauge at {pair}, {d}, {a}"
                );
                count += 1;
            }
        }
    }
    assert_eq!(count, 55 * 32 * 11);
    assert!(nonzero > 0);
    for kind in [
        TargetSector::Graviton,
        TargetSector::FourForm,
        TargetSector::RaritaSchwinger,
    ] {
        let sector = target_sector_complex(kind);
        assert!(sector.curvature.multiply(&sector.gauge).is_zero());
        assert!(sector.euler_lagrange.multiply(&sector.gauge).is_zero());
    }

    // In the independent Y block, the only Lorentz map to an algebraic
    // A3 is the rank-three Clifford projection. For an epsilon lift into
    // all of End(S), exhibit an actual nonzero p wedge delta A3 coefficient.
    let a3 = form_layout(3).mask_to_index[0b111].unwrap();
    let derivative = 0;
    let (epsilon, gamma) = gamma_word(0b111, derivative);
    let mut p3 = [0; V];
    p3[3] = 1;
    let (row, coefficient) = target_sector_complex(TargetSector::FourForm)
        .curvature
        .column_terms(a3)
        .into_iter()
        .find(|(_, term)| term.monomial.exponents == p3)
        .unwrap();
    assert_eq!(coefficient.imaginary_numerator, 0);
    let value = rr(
        gamma * coefficient.real_numerator,
        32 * coefficient.real_denominator,
    );
    assert_ne!(value, r(0));
    assert_eq!(form_layout(4).index_to_mask[row], 0b1111);

    // A(D^0Y) must contribute already here: psi(Y) has one D, so
    // W^2(p wedge psi(Y)) has weight 3. D(p wedge A(Y)) raises
    // weight by 3, and all allowed local higher-order A are too late.
    // Conversely A(Y)=0 does not kill the Y curl. Evaluate one monomial
    // D_e Y^beta_c and a distinct translation axis to witness this.
    let a = 0;
    let beta = 0;
    let c = 0;
    let gc = gamma_charge();
    let (d, _) = gc[a][c];
    let psi = gc
        .iter()
        .enumerate()
        .filter_map(|(axis, columns)| {
            let (d_prime, g) = columns[c];
            (d_prime == d).then_some((axis * S + beta, ExactQi::i().scaled(&rr(g, 16))))
        })
        .collect::<SpinForm>();
    let curl = momentum_wedge(&psi, 1, 3);
    let image = scale(act::<true>(&act::<true>(&curl, 2), 3), rr(-1, 4));
    let (&image_row, image_coefficient) = image.first_key_value().unwrap();

    if let Some(out) = std::env::var_os("ADYNKRA_FK_TRIANGULAR_SOURCE_RECEIPT") {
        let payload = serde_json::json!({
            "schema": "11d-alternate-strict-triangular-gauge-join-v1",
            "threeform": "U in 1408 plus 320, delta U=(25/28 P0+11/8 P1) C^-1 DB",
            "rarita": "Y in End(S), delta_epsilon Y^beta_c=D_c epsilon^beta",
            "diagonal_B": "add 4 delta_epsilon Y(chi_B) to K_U(B), chi_B=T^2 P2 C^-1 D B/220",
            "exact_B_D_p_coefficients_checked": count,
            "nonzero_precompensation_coefficients": nonzero,
            "sign_mutation_rejected": changed_sign_rejected,
            "target_FK_and_EK_exact_sectors": ["graviton", "four-form", "Rarita-Schwinger"],
            "algebraic_A_from_Y_breaks_epsilon_gauge": {
                "A3_row": a3, "F4_row": row, "epsilon": epsilon, "D": derivative,
                "momentum_axis":3, "coefficient":[*value.numer(), *value.denom()]
            },
            "Y_nonzero_pinned_image": {
                "Y_row": beta, "Y_column": c, "D": d, "momentum_axis": 3,
                "fundamental_spin_fourform_row": image_row,
                "coefficient":[*image_coefficient.real.numer(),*image_coefficient.real.denom(),
                    *image_coefficient.imaginary.numer(),*image_coefficient.imaginary.denom()]
            },
            "boundary":"Strict target curvature and Euler gauge identities lift in this alternate source. The independent Y sector cannot preserve the unchanged physical descendant in this fixed extraction ansatz. This is not the frozen physical F or K."
        });
        fs::write(out, serde_json::to_vec_pretty(&payload).unwrap()).unwrap();
    }
    eprintln!(
        "triangular B lift cancels {nonzero} nonzero gravitino variations in {count} formal checks; Y-only descendant obstruction witnessed"
    );
}
