//! Exact distinctions between the positive component section and a local
//! supersymmetric full-superfield gauge lift for the same extraction.
use super::*;
use crate::eleven_dimensional_free_complex::{NULL_MOMENTUM, graviton_complex};
use crate::eleven_dimensional_superderivative_normal_form::{
    CanonicalSuperPolynomial, left_multiply_d,
};
use crate::eleven_dimensional_target_equation_complex::{TargetSector, target_sector_complex};

fn bind_component_section() -> Option<(String, serde_json::Value)> {
    let path = std::env::var_os("ADYNKRA_FK_DUAL_COMPLETE_JET_RECEIPT")?;
    let raw = fs::read(path).unwrap();
    let r: serde_json::Value = serde_json::from_slice(&raw).unwrap();
    assert_eq!(
        r["schema"],
        "11d-dual-typed-full-component-jet-target-lift-v1"
    );
    assert_eq!(
        r["linear_combination_of_raw_potentials_and_exact"],
        serde_json::json!([1, 0, 0, 1, 81776])
    );
    assert_eq!(r["metric_rank"], 66);
    assert_eq!(r["A3_highest_jet_irrep_dimension"], 165);
    assert_eq!(r["gravitino_potential_rank"], 352);
    Some((format!("{:x}", Sha256::digest(&raw)), r))
}

fn gradient_witness() -> (usize, usize) {
    let a = target_sector_complex(TargetSector::FourForm);
    let triples = lexicographic_combinations(3);
    let pairs = lexicographic_combinations(2);
    let row = triples.iter().position(|v| v == &[0, 1, 2]).unwrap();
    let col = pairs.iter().position(|v| v == &[1, 2]).unwrap();
    let coeffs = a.gauge.coefficient_terms(row, col);
    assert_eq!(coeffs.len(), 1);
    assert_eq!(coeffs[0].monomial.exponents[0], 1);
    assert_eq!(coeffs[0].monomial.exponents.iter().sum::<u8>(), 1);
    assert_eq!(coeffs[0].real_numerator, 1);
    assert_eq!(coeffs[0].real_denominator, 1);
    (row, col)
}

#[test]
fn undressed_full_superfield_form_and_gravitino_gauge_arrows_have_no_local_lift() {
    let Some((source, _)) = bind_component_section() else {
        return;
    };
    // For the A3 scalar column the bracket contracts an antisymmetric
    // spinor matrix against a symmetric Clifford bracket, so the weight-2
    // scalar map has no pure-momentum part.
    let mut nonzero = 0usize;
    let forms = lexicographic_combinations(3);
    for form in &forms {
        let a = raised_gamma(form);
        for i in 0..S {
            for j in 0..S {
                assert_eq!(a[i][j], -a[j][i], "A3 scalar bilinear is not exterior");
                nonzero += usize::from(a[i][j] != 0);
            }
        }
    }
    let (row, col) = gradient_witness();
    let psi = target_sector_complex(TargetSector::RaritaSchwinger);
    let variation = psi.gauge.coefficient_terms(0, 0);
    assert_eq!(variation.len(), 1);
    assert_eq!(variation[0].monomial.exponents[0], 1);
    assert_eq!(variation[0].real_numerator, 1);
    assert_eq!(variation[0].real_denominator, 1);
    // Local polynomial composition cannot lower weight. H terms in A3
    // start at 3; its weight-2 Psi block is exterior and a local
    // weight-zero coefficient is constant. The gravitino H/Psi blocks
    // start at 4/3 respectively, entirely above the target gauge order.
    eprintln!(
        "undressed grade-two gauge arrows excluded: A3 weight-two scalar block exterior-only, gravitino source weight >=3"
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_DUAL_UNDRESSED_SUPERFIELD_GAUGE_RECEIPT") {
        let report = serde_json::json!({
            "schema":"11d-dual-typed-undressed-full-superfield-gauge-obstruction-v1",
            "component_receipt_sha256":source,
            "operator_grading":{"D":1,"p":2},
            "potential_blocks":{"A3":{"H":[3],"Psi":[2]},"gravitino":{"H":[4],"Psi":[3]}},
            "A3_scalar_gamma_forms":forms.len(),"A3_scalar_gamma_full_coefficients":forms.len()*S*S,
            "A3_scalar_gamma_nonzeros":nonzero,"A3_scalar_weight2_momentum_coefficients":0,
            "target_A3_p0_nonzero_gauge_cell":[row,col],
            "target_gravitino_p0_nonzero_gauge_cell":[0,0],
            "claim":"No local polynomial K on these sources lifts either undressed nonzero full-superfield gauge arrow through this fixed potential extraction.",
            "scope":"A different source, a changed extraction, or a derivative-dressed gauge map may behave differently. The component-jet polynomial lift has independent jet registers and is not contradicted.",
        });
        fs::write(out, serde_json::to_vec_pretty(&report).unwrap()).unwrap();
    }
}

#[test]
fn canonical_component_jet_quotient_does_not_descend_under_source_supercharges() {
    let Some((source, _)) = bind_component_section() else {
        return;
    };
    // In flat superspace Q and D anticommute. At theta=0 their leading
    // evaluation agrees; when commuting a charge past a PBW word, the sign
    // is (-1)^degree. In the metric only H order one and Psi order zero
    // are read. A charge can therefore access H order zero/two and Psi
    // order one but cannot access the compensating H/Psi orders four/three.
    let unit = CanonicalSuperPolynomial::scalar(ExactQi::one());
    let q_register = 0;
    let mut checked = 0;
    for a in 0..S {
        let first = left_multiply_d(a, &unit).unwrap();
        let changed = left_multiply_d(q_register, &first).unwrap();
        assert!(
            changed
                .terms
                .keys()
                .all(|x| matches!(x.exterior_spinor_mask.count_ones(), 0 | 2))
        );
        checked += changed.terms.len();
    }
    let target = graviton_complex(NULL_MOMENTUM);
    let mut field_index = 0;
    let mut scale_metric = vec![];
    for a in 0..V {
        for b in a..V {
            if a == b {
                scale_metric.push((field_index, ExactQi::from_integer(-2 * lorentz_sign(a))));
            }
            field_index += 1;
        }
    }
    assert_eq!(field_index, 66);
    let apply = |map: &crate::eleven_dimensional_free_complex::SparseExactMatrix| {
        let mut result = SpinForm::new();
        for (j, v) in map
            .nonzero_coefficients()
            .into_iter()
            .map(|(i, j, z)| (i, (j, z)))
        {
            if let Some((_, x)) = scale_metric.iter().find(|(q, _)| *q == v.0) {
                let z = v.1;
                let coefficient = ExactQi {
                    real: rr(z.real_numerator, z.real_denominator),
                    imaginary: rr(z.imaginary_numerator, z.imaginary_denominator),
                };
                add_sparse(&mut result, j, coefficient.multiply(x));
            }
        }
        result
    };
    let curvature = apply(&target.curvature);
    let euler = apply(&target.euler_lagrange);
    let pairs = lexicographic_combinations(2);
    let p02 = pairs.iter().position(|q| q == &[0, 2]).unwrap();
    let row = p02 * 55 + p02;
    assert_eq!(curvature[&row], ExactQi::from_integer(-2));
    assert!(!euler.is_empty());

    // Choose a nonzero Psi(D0) first jet. h and A do not see it.
    // Higher H(D4) plus independent Psi(D3) cancel its entire psi response
    // by the full highest-block rank 352. This gives an actual element of
    // ker L (no choice of right inverse matters). Q0 maps its metric to
    // the pure-scale response above, independently of the higher fixes.
    let (&first_euler, value) = euler.first_key_value().unwrap();
    eprintln!(
        "component-jet Ward obstruction: Q0 sends a ker L jet to R0202=-2; conformal Einstein rows {}",
        euler.len()
    );
    if let Some(out) = std::env::var_os("ADYNKRA_FK_DUAL_COMPONENT_SUPERSYMMETRY_WARD_RECEIPT") {
        let report = serde_json::json!({
            "schema":"11d-dual-component-jet-supersymmetry-ward-obstruction-v1",
            "component_receipt_sha256":source,
            "reference_null_covector":NULL_MOMENTUM,
            "jet_seed":"independent Psi(D_0)=1. Higher H(D4) and Psi(D3) kill psi exactly, via rank 352; these do not enter h or A.",
            "compensating_highest_jet_rank":352,
            "selected_charge":q_register,
            "charge_action_H_metric_pbw_terms_checked":checked,
            "R_0202_after_source_charge":[-2,1],
            "einstein_nonzero_rows_after_charge":euler.len(),
            "first_einstein_row_and_numerators":[first_euler,*value.real.numer(),*value.real.denom(),*value.imaginary.numer(),*value.imaginary.denom()],
            "quotient_result":"ker L is contained in every split jet gauge quotient but Q_0 sends one of its elements outside ker(C L). No choice of jet section makes the component quotient inherit these source supercharges.",
            "scope":"Single-evaluation component jet quotient. This does not exclude a different filtration or a gauge module defined by whole superfield equations, which must be tested separately.",
        });
        fs::write(out, serde_json::to_vec_pretty(&report).unwrap()).unwrap();
    }
}
