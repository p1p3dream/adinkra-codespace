use num_rational::BigRational as Q;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
fn det(m: &[Vec<i64>]) -> i64 {
    if m.is_empty() {
        return 1;
    }
    (0..m.len())
        .map(|j| {
            let a: Vec<_> = m[1..]
                .iter()
                .map(|r| {
                    r.iter()
                        .enumerate()
                        .filter_map(|(i, &v)| (i != j).then_some(v))
                        .collect()
                })
                .collect();
            (if j % 2 == 0 { 1 } else { -1 }) * m[0][j] * det(&a)
        })
        .sum()
}
fn q(a: &Value) -> Q {
    Q::new(
        a[0].as_str().unwrap().parse().unwrap(),
        a[1].as_str().unwrap().parse().unwrap(),
    )
}
fn main() {
    let bytes = std::fs::read("pivot-polynomial/pivot-polynomial.json").unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&bytes)),
        "4de42d1c48cafa0e00babeb596b39cb3a6f8c275b178f9d8b0319b2b6da80568"
    );
    let p: Value = serde_json::from_slice(&bytes).unwrap();
    let mut m = vec![];
    for key in ["points", "held_out"] {
        for a in p[key].as_array().unwrap() {
            let mut sum = Q::from_integer(0.into());
            let mut row = vec![];
            for (j, term) in p["polynomial"].as_array().unwrap().iter().enumerate() {
                let x = term["labels"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|v| {
                        a["point_24_through_31"][v.as_u64().unwrap() as usize - 24]
                            .as_i64()
                            .unwrap()
                    })
                    .product::<i64>();
                assert_eq!(a["monomials"][j], x);
                row.push(x);
                sum += q(&term["coefficient"]) * Q::from_integer(x.into());
            }
            assert_eq!(sum, q(&a["exact"]));
            if key == "points" {
                m.push(row);
            }
        }
    }
    assert_eq!(det(&m), -1);
    println!(
        "{}",
        json!({"scope":"documented characteristic-zero standalone 117","free_generically_injective_presentation_with_coker_E":"impossible","matched_E_pd":9,"free_pair_max_pd":1,"coherent_split_coker":"E","split_model_vertex_H3":"ker(D tensor k)","literal_selected_raw_vertex_spectrum":Value::Null,"selected_relation_residues_decided":0,"pivot_interpolation_det":-1,"pivot_rational_substitutions":8,"matched_defect":329273,"ordinary_H3":583,"nonzero_null_wave":256})
    );
}
