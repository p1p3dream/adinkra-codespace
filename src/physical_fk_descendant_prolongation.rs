//! Prolong the unchanged four-form descendant once at nonnull momentum.
use super::*;
use crate::eleven_dimensional_superderivative_normal_form::{
    CanonicalSuperPolynomial, left_multiply_d,
};

const P: usize = 0;
const SAMPLE: u16 = 0b1110;

fn transverse(degree: usize) -> impl Iterator<Item = u16> {
    form_layout(degree)
        .index_to_mask
        .iter()
        .copied()
        .filter(|m| m & (1 << P) == 0)
}

/// Derive every translation coefficient from the pinned ordered PBW product.
fn translation_coefficients() -> [[[i64; V]; S]; S] {
    let charge = real_charge();
    let inverse: [(usize, i64); S] = std::array::from_fn(|a| {
        let col = (0..S).find(|&d| charge[a][d] != 0).unwrap();
        (col, -i64::from(charge[a][col]))
    });
    let unit = CanonicalSuperPolynomial::scalar(ExactQi::one());
    let odd: [CanonicalSuperPolynomial; S] =
        std::array::from_fn(|a| left_multiply_d(a, &unit).unwrap());
    std::array::from_fn(|a| {
        std::array::from_fn(|b| {
            let (i, x) = inverse[a];
            let (j, y) = inverse[b];
            let mut result = left_multiply_d(i, &odd[j]).unwrap();
            result.add_assign(&left_multiply_d(j, &odd[i]).unwrap());
            let mut row = [0; V];
            for (m, z) in result.terms {
                assert_eq!(m.exterior_spinor_mask, 0);
                assert_eq!(m.momentum.exponents.iter().sum::<u16>(), 1);
                assert_eq!(z.real, r(0));
                assert_eq!(*z.imaginary.denom(), 1);
                let axis = m.momentum.exponents.iter().position(|&v| v == 1).unwrap();
                row[axis] = x * y * z.imaginary.numer();
            }
            row
        })
    })
}

fn translation_01(axis1: i64) -> [[i64; S]; S] {
    let coefficients = translation_coefficients();
    std::array::from_fn(|a| {
        std::array::from_fn(|b| coefficients[a][b][P] + axis1 * coefficients[a][b][1])
    })
}

#[test]
fn frozen_unchanged_descendant_global_translation_fixture() {
    let coefficients = translation_coefficients();
    let gamma = gamma_columns();
    let shifts = (0..V)
        .map(|v| {
            let k = (0..S).find(|&b| coefficients[0][b][v] != 0).unwrap();
            for a in 0..S {
                for b in 0..S {
                    assert_eq!(coefficients[a][b][v], coefficients[b][a][v]);
                    assert_eq!(coefficients[a][b][v].abs(), i64::from((a ^ b) == k));
                }
            }
            assert_eq!(k, gamma[P][0].0 ^ gamma[v][0].0);
            k
        })
        .collect::<Vec<_>>();
    if let Some(out) = std::env::var_os("ADYNKRA_FK_DESCENDANT_GLOBAL_TRANSLATION") {
        let payload = serde_json::json!({
            "schema": "11d-unchanged-descendant-global-translation-v1",
            "gamma_columns": gamma,
            "translation_i_coefficients": coefficients,
            "translation_xor": shifts,
        });
        fs::write(out, serde_json::to_vec(&payload).unwrap()).unwrap();
    }
}

type SparseCoefficientRow = BTreeMap<usize, i64>;
type ExteriorCoefficients = Vec<Vec<Vec<(usize, i64)>>>;

struct DescendantFixture {
    forms: Vec<u16>,
    vectors: Vec<u16>,
    w2: ExteriorCoefficients,
    gamma_xor: [usize; V],
    translation: [[i64; S]; S],
}

fn fixture(null: bool) -> DescendantFixture {
    fixture_01(i64::from(null))
}

fn fixture_01(axis1: i64) -> DescendantFixture {
    let forms = transverse(3).collect::<Vec<_>>();
    let vectors = transverse(1).collect::<Vec<_>>();
    assert_eq!(forms.len(), 120);
    assert_eq!(vectors.len(), 10);
    let mut w2 = vec![vec![Vec::<(usize, i64)>::new(); S]; forms.len()];
    let gamma_xor: [usize; V] = std::array::from_fn(|a| {
        let x = gamma_columns()[a][0].0;
        for s in 0..S {
            assert_eq!(gamma_columns()[a][s].0, s ^ x);
        }
        x
    });
    for (i, &m) in vectors.iter().enumerate() {
        for gamma_input in 0..S {
            let seed = SpinForm::from([(
                form_layout(1).mask_to_index[m as usize].unwrap() * S + gamma_input,
                ExactQi::one(),
            )]);
            let mut projected = SpinForm::new();
            for (k, z) in act::<true>(&act::<true>(&seed, 1), 2) {
                let mut mask = form_layout(3).index_to_mask[k / S];
                let mut sign = 1;
                if mask & 1 != 0 {
                    if axis1 == 0 || mask & 2 != 0 {
                        continue;
                    }
                    // For p=e^0+axis1 e^1, replace e^0 with -axis1 e^1 in
                    // the exterior algebra modulo p.
                    mask ^= 3;
                    sign = -axis1;
                }
                if let Some(j) = forms.iter().position(|&v| v == mask) {
                    add_sparse(&mut projected, j * S + k % S, z.scaled(&r(sign)));
                }
            }
            for (k, z) in projected {
                assert_eq!(z.imaginary, r(0));
                let q = z.real / r(2);
                assert_eq!(*q.denom(), 1);
                assert!(!q.numer().eq(&0));
                w2[k / S][k % S].push((i * S + gamma_input, *q.numer()));
            }
        }
    }
    DescendantFixture {
        forms,
        vectors,
        w2,
        gamma_xor,
        translation: translation_01(axis1),
    }
}

#[test]
fn frozen_unchanged_descendant_plane_interpolation_is_exact() {
    let f0 = fixture_01(0);
    let f1 = fixture_01(1);
    let f2 = fixture_01(2);
    assert_eq!(f0.forms, f1.forms);
    assert_eq!(f0.forms, f2.forms);
    assert_eq!(f0.vectors, f2.vectors);
    assert_eq!(f0.gamma_xor, f2.gamma_xor);
    let mut projected_rows = 0;
    for j in 0..f2.forms.len() {
        for s in 0..S {
            let mut coeff = BTreeMap::<usize, i64>::new();
            for (f, weight) in [(&f0, 1), (&f1, -2), (&f2, 1)] {
                for &(i, x) in &f.w2[j][s] {
                    *coeff.entry(i).or_default() += weight * x;
                }
            }
            assert!(coeff.values().all(|&x| x == 0), "{j} {s}");
            projected_rows += 1;
        }
    }
    for a in 0..S {
        for b in 0..S {
            assert_eq!(
                f0.translation[a][b] + f2.translation[a][b],
                2 * f1.translation[a][b]
            );
        }
    }
    if let Some(out) = std::env::var_os("ADYNKRA_FK_DESCENDANT_PLANE_INTERPOLATION") {
        let payload = serde_json::json!({
            "schema":"11d-unchanged-descendant-plane-interpolation-v1",
            "weights_checked":[0,1,2],
            "clifford_wedge_rows":projected_rows,
            "translation_cells":S*S,
            "reference_plane_degree_bound":1,
            "reason":"each nonzero resulting form contains at most one factor of the eliminated e0",
            "at_two":{"forms":f2.forms,"vectors":f2.vectors,"w2":f2.w2,
                      "gamma_xor":f2.gamma_xor,"translation_i_coefficient":f2.translation},
        });
        fs::write(out, serde_json::to_vec(&payload).unwrap()).unwrap();
    }
}

fn system(
    fixture: &DescendantFixture,
) -> (Vec<((u16, usize, usize), SparseCoefficientRow, i64)>, usize) {
    let DescendantFixture {
        forms,
        vectors,
        w2,
        gamma_xor,
        translation,
    } = fixture;
    let time_xor = translation[0].iter().position(|&x| x != 0).unwrap();
    for a in 0..S {
        for b in 0..S {
            assert_eq!(translation[a][b], translation[b][a]);
            assert_eq!(translation[a][b].abs(), i64::from((a ^ b) == time_xor));
        }
    }
    let triple_xor = |m: u16| {
        (0..V)
            .filter(|&a| m & (1 << a) != 0)
            .fold(0, |v, a| v ^ gamma_xor[a])
    };
    let sector = time_xor ^ triple_xor(SAMPLE);
    let variable = |b: usize, v: usize, sector: usize| {
        let i = v / S;
        let gamma = v % S;
        assert_eq!(
            b ^ gamma ^ gamma_xor[vectors[i].trailing_zeros() as usize],
            sector
        );
        i * S + b
    };
    let mut rows = Vec::new();
    let mut outside = 0;
    for (j, &m) in forms.iter().enumerate() {
        for a in 0..S {
            for b in a..S {
                let row_sector = a ^ b ^ triple_xor(m);
                let rhs = if m == SAMPLE { translation[a][b] } else { 0 };
                if row_sector != sector {
                    assert_eq!(rhs, 0);
                    for &(v, _) in &w2[j][a] {
                        variable(b, v, row_sector);
                    }
                    for &(v, _) in &w2[j][b] {
                        variable(a, v, row_sector);
                    }
                    outside += 1;
                    continue;
                }
                let mut row = SparseCoefficientRow::new();
                for &(v, c) in &w2[j][a] {
                    *row.entry(variable(b, v, sector)).or_default() += c;
                }
                for &(v, c) in &w2[j][b] {
                    *row.entry(variable(a, v, sector)).or_default() += c;
                }
                row.retain(|_, v| *v != 0);
                rows.push(((m, a, b), row, rhs));
            }
        }
    }
    assert_eq!(rows.len() + outside, 120 * 32 * 33 / 2);
    (rows, sector)
}

#[test]
fn frozen_unchanged_descendant_first_prolongation_system() {
    let data = fixture(false);
    let (rows, sector) = system(&data);
    assert!(rows.iter().any(|(_, _, rhs)| *rhs != 0));
    if let Some(out) = std::env::var_os("ADYNKRA_FK_DESCENDANT_PROLONGATION_SYSTEM") {
        let payload = serde_json::json!({
            "schema":"11d-unchanged-fourform-descendant-first-prolongation-v1",
            "momentum_axis":P,"transverse_A3_basis_mask":SAMPLE,
            "variable_form_masks":data.vectors,"coefficient_sector":sector,
            "rows":rows,
        });
        fs::write(out, serde_json::to_vec(&payload).unwrap()).unwrap();
    }
    if let Some(out) = std::env::var_os("ADYNKRA_FK_DESCENDANT_PROLONGATION_FIXTURE") {
        let payload = serde_json::json!({
            "schema":"11d-unchanged-fourform-descendant-pbw-fixture-v1",
            "momentum_axis":P,"forms":data.forms,"vectors":data.vectors,
            "w2":data.w2,"gamma_xor":data.gamma_xor,"translation_i_coefficient":data.translation,
        });
        fs::write(out, serde_json::to_vec(&payload).unwrap()).unwrap();
    }
    eprintln!(
        "frozen D F4 first prolongation at p=e0: {} rows, {} variables, sector {sector}",
        rows.len(),
        data.vectors.len() * S
    );
}

#[test]
fn frozen_unchanged_descendant_null_fixture() {
    let data = fixture(true);
    assert_eq!(data.gamma_xor[0], data.gamma_xor[1]);
    assert_eq!(
        data.translation
            .iter()
            .filter(|row| row.iter().any(|&x| x != 0))
            .count(),
        16
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_NULL_DESCENDANT_PROLONGATION_FIXTURE") {
        let payload = serde_json::json!({
            "schema":"11d-unchanged-fourform-descendant-pbw-fixture-v1",
            "momentum_axes":[0,1],"forms":data.forms,"vectors":data.vectors,
            "w2":data.w2,"gamma_xor":data.gamma_xor,"translation_i_coefficient":data.translation,
        });
        fs::write(out, serde_json::to_vec(&payload).unwrap()).unwrap();
    }
    if let Some(out) = std::env::var_os("ADYNKRA_FK_NULL_DESCENDANT_EULER_FIXTURE") {
        use crate::eleven_dimensional_target_equation_complex::{
            TargetSector, target_sector_complex,
        };
        let restrict = |kind, columns: Vec<usize>| {
            let matrix = &target_sector_complex(kind).euler_lagrange;
            columns
                .into_iter()
                .map(|col| {
                    let mut exact = SpinForm::new();
                    for (row, term) in matrix.column_terms(col) {
                        if term.monomial.exponents[2..].iter().any(|&x| x != 0) {
                            continue;
                        }
                        add_sparse(
                            &mut exact,
                            row,
                            ExactQi {
                                real: rr(term.real_numerator, term.real_denominator),
                                imaginary: rr(term.imaginary_numerator, term.imaginary_denominator),
                            },
                        );
                    }
                    exact
                        .into_iter()
                        .map(|(row, q)| {
                            (
                                row,
                                [
                                    *q.real.numer(),
                                    *q.real.denom(),
                                    *q.imaginary.numer(),
                                    *q.imaginary.denom(),
                                ],
                            )
                        })
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        };
        let input_psi = data
            .vectors
            .iter()
            .flat_map(|m| {
                let a = m.trailing_zeros() as usize;
                (0..S).map(move |alpha| a * S + alpha)
            })
            .collect::<Vec<_>>();
        let input_a = data
            .forms
            .iter()
            .map(|&m| form_layout(3).mask_to_index[m as usize].unwrap())
            .collect::<Vec<_>>();
        let payload = serde_json::json!({
            "schema":"11d-null-transverse-potential-euler-fixture-v1",
            "momentum_axes":[0,1],"psi":restrict(TargetSector::RaritaSchwinger,input_psi),
            "a3":restrict(TargetSector::FourForm,input_a),
        });
        fs::write(out, serde_json::to_vec(&payload).unwrap()).unwrap();
    }
}

#[test]
fn primitive_threeform_alone_is_full_timelike_but_deficient_null() {
    let cut = |mut f: SpinForm, degree: usize| {
        f.retain(|&row, _| form_layout(degree).index_to_mask[row / S] & 1 == 0);
        f
    };
    let mut checked = 0;
    for a in 1..V {
        let component = form_layout(1).mask_to_index[1 << a].unwrap();
        for alpha in 0..S {
            let v = SpinForm::from([(component * S + alpha, ExactQi::one())]);
            let w2 = cut(act::<true>(&act::<true>(&v, 1), 2), 3);
            let t2w2 = act::<false>(&act::<false>(&w2, 3), 2);
            let wt = cut(act::<true>(&act::<false>(&v, 1), 0), 1);
            let mut expected = scale(v, r(112));
            axpy(&mut expected, &wt, r(32));
            assert_eq!(t2w2, expected);
            checked += 1;
        }
    }
    let gc = gamma_columns();
    let null_rows = (0..S)
        .filter_map(|j| {
            let (a, x) = gc[0][j];
            let (b, y) = gc[1][j];
            assert_eq!(a, b);
            (x + y != 0).then_some(a)
        })
        .collect::<BTreeSet<_>>();
    assert_eq!(null_rows.len(), 16);
    // The transverse nine gamma matrices must preserve the rank-16
    // kernel of Gamma(e0+e1). Check the signed-column anticommution.
    for a in 2..V {
        for j in 0..S {
            let (b, x) = gc[a][j];
            for h in 0..2 {
                let (c, y) = gc[h][b];
                let (d, z) = gc[h][j];
                let (e, w) = gc[a][d];
                assert_eq!((c, y * x), (e, -w * z));
            }
        }
    }
    let null_kernel_lower_bound = (36 - 9) * 16;
    if let Some(out) = std::env::var_os("ADYNKRA_FK_PRIMITIVE_DESCENDANT_CAPACITY") {
        let payload = serde_json::json!({
           "schema":"11d-primitive-threeform-descendant-capacity-v1",
           "verified_timelike_T2W2_columns":checked,
           "T2W2_equals":"112 I + 32 W_perp T_perp",
           "timelike_eigenvalues":[112,432],
           "transverse_null_gamma_kernel":16,
           "null_primitive_threeform_kernel_lower_bound":null_kernel_lower_bound,
           "closed_descendant_quotient_dimension":3520,
           "null_image_upper_bound":3520-null_kernel_lower_bound,
        });
        fs::write(out, serde_json::to_vec_pretty(&payload).unwrap()).unwrap();
    }
}
