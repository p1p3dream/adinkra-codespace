// Evidence join and exact low-dimensional controls, not a physical lattice simulation.
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{fs, path::Path};
type M = [[i64; 4]; 4];
fn mul(a: M, b: M) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|k| a[i][k] * b[k][j]).sum()))
}
fn tr(a: M) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| a[j][i]))
}
fn rk(mut m: M) -> usize {
    let mut h = 0;
    for c in 0..4 {
        if let Some(i) = (h..4).find(|&i| m[i][c] != 0) {
            m.swap(h, i);
            for i in h + 1..4 {
                let (n, d) = (m[i][c], m[h][c]);
                for j in c..4 {
                    m[i][j] = d * m[i][j] - n * m[h][j];
                }
            }
            h += 1;
        }
    }
    h
}
fn id() -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| i64::from(i == j)))
}
fn pin(f: &str, h: &str) -> Vec<u8> {
    let b = fs::read(Path::new(f)).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h, "{f}");
    b
}
fn v(f: &str, h: &str) -> Value {
    serde_json::from_slice(&pin(f, h)).unwrap()
}
fn main() {
    let inputs = [
        (
            "../p05_full32_standalone_117_irreducible_wave_carrier-20261205.tar.gz",
            "a1aaca4d6aa10ded43b91defa7cf41d15c1452198572dfa43e122e7bee8bcf3f",
        ),
        (
            "../p05_full32_standalone_117_generic_transport-20261205.md",
            "7d7a16525688dc4d656fa499d3a6cbda8d066f0a85f20c38b2cfeb451a689d12",
        ),
        (
            "../p05_full32_standalone_117_punctured_null_review-20261208.md",
            "87824151ca485b9696cbd04c063de230a72b62996ebe0529a5949fe0652f5b2a",
        ),
    ];
    for (f, h) in inputs {
        pin(f, h);
    }
    let sw = v(
        "../p05_full32_cartan_ordered_product_swap-20261203.json",
        "55aa1109d280aec858f361a8cfe518d556280ce8dffa4d2ced1d7ec005db399a",
    );
    let iso = v(
        "../p05_full32_cartan_opposite_isotropic_pair-20261203.json",
        "8e1c4ed2068cf47866d97d465f27288b8e210ed5b15909fcfed732ca302fab7c",
    );
    assert_eq!(iso["isotropic_labels"], json!(["e0", "e15"]));
    assert_eq!(sw["columns"][0], json!([15, 1]));
    assert_eq!(sw["columns"][15], json!([0, 1]));
    let op = v(
        "frame/selected-opposite-v2.json",
        "52688bd376e1bbbf7353e38f53a2b0c826347b339b681491e391306adf10f0be",
    );
    assert_eq!(
        op["equation_sha"],
        "8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796"
    );
    let mut checks = 0;
    let mut ranks = Vec::new();
    for k in [2, -2] {
        assert_eq!(sw[if k == 2 { "kappa_plus" } else { "kappa_minus" }], k);
        // Free Clifford order basis 1,a,b,ab. S uses ab/delta as the last generator.
        for t in [-2, -1, 0, 1, 2] {
            let mut af = M::default();
            af[1][0] = 1;
            af[3][2] = 1;
            let mut bf = M::default();
            bf[2][0] = 1;
            bf[0][1] = k * t;
            bf[3][1] = -1;
            bf[2][3] = k * t;
            let mut ae = af;
            ae[3][2] = t;
            let mut be = bf;
            be[3][1] = -t;
            be[2][3] = k;
            let mut d = id();
            d[3][3] = t;
            for (a, b) in [(af, bf), (ae, be)] {
                assert_eq!(mul(a, a), M::default());
                assert_eq!(mul(b, b), M::default());
                let (ab, ba) = (mul(a, b), mul(b, a));
                for i in 0..4 {
                    for j in 0..4 {
                        assert_eq!(ab[i][j] + ba[i][j], k * t * id()[i][j]);
                    }
                }
            }
            assert_eq!(mul(ae, d), mul(d, af));
            assert_eq!(mul(be, d), mul(d, bf));
            checks += 1;
            if t == 0 {
                let (f, e) = (mul(af, bf), mul(ae, be));
                assert_eq!((rk(f), rk(e)), (1, 0));
                assert_eq!(rk(mul(tr(af), tr(bf))), rk(f));
                assert_eq!(rk(d), 3);
                assert_eq!(rk(id()), 4);
                ranks.push(json!({"kappa":k,"field":rk(f),"equation":rk(e),"contragredient_signed_difference":1,"identity_arrow_control_difference":0}));
            }
        }
        let resultant = (0 - k) * (2 * k - k);
        assert_eq!(resultant, -4);
    }
    let wave = 256;
    let n = 65536 * (560 + 560);
    let choices: Vec<_> = [0, wave]
        .iter()
        .flat_map(|&m| [0, wave].into_iter().map(move |d| (m, d)))
        .filter(|&(m, d)| !(m == wave && d != 0 || m == 0 && d == 0))
        .collect();
    assert_eq!(choices, [(0, 256), (256, 0)]);
    assert!(choices.iter().all(|&(m, d)| i32::abs(m - d) == 256));
    println!("{}",serde_json::to_string_pretty(&json!({"scope":"actual standalone-117 free selected lattices on opposite normal traits at nonzero null momentum; characteristic zero conditional on documented identifications","lattice_inputs":inputs,"selected_field_frame_sha":op["field_sha"],"selected_equation_frame_sha":op["equation_sha"],"selected_rank":n,"unit_factors":n-wave,"simple_normal_factors":wave,"compatible_selected_m_d":choices,"signed_selected_branch":Value::Null,"absolute_ordered_product_rank_difference":wave,"minimum_null_corank_of_Ward_comparison":wave,"minimum_normal_determinant_order_if_generically_nonsingular":2*wave,"required_physical_normal_determinant_order":wave,"minimum_nullity_of_kinetic_if_ordinary_first_normal_preserved":2*wave,"perfect_regular_pairing":false,"zero_momentum_specialization_used":false,"controls":{"algebraic_resultant":-4,"integer_trait_samples":checks,"small_control_ranks":ranks,"small_examples_not_used_to_select_a_physical_sign":true}})).unwrap());
}
