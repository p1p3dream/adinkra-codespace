// Verify the evidence join without running a projection or source computation.
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, fs, path::Path};
fn hash(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn read(dir: &Path, name: &str, h: &str) -> Vec<u8> {
    let b = fs::read(dir.join(name)).unwrap();
    assert_eq!(hash(&b), h, "{name}");
    b
}
fn arr(v: &Value) -> Vec<i64> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_i64().unwrap())
        .collect()
}
fn main() {
    let dir = Path::new(".");
    let inputs = [
        (
            "../p05_117_vertex_exact_thresholds_20261209/layers.json",
            "9899b961fc8e13fc7bc6c3531d803e333408189d1fcc6988d409ebc48ef18cea",
        ),
        (
            "../p05_117_origin_ordinary_comparator_20261209/origin.json",
            "f8c5ab7b1ee7d1711734cfbf4cbc369efe9bda481c519ea5fde6c2c5496b870a",
        ),
        (
            "../p05_117_origin_ordinary_comparator_20261209/null-base-change.json",
            "2bb10de8e99c9a58d35aad204b8b9fb1d76aa2ac293171a12ce9338d7a1ed5c2",
        ),
        (
            "../p05_117_origin_derived_20261209/tor-spectrum.json",
            "d87bc69207a74054e8d840ad172320b316f725c1a4689a4597eb58d761531d48",
        ),
        (
            "../p05_117_origin_derived_20261209/vertex-kernel-bound.json",
            "fb4e85328d5d7ac18857afc8d2d1451bc8b751872a31ee8aa7aab7ff41f3f374",
        ),
        (
            "receipts/relations.json",
            "cf559c2121fa64a0073521cdb2c3e8940a5bf58cf2aee21c824884e66586ff3e",
        ),
    ];
    let v: Vec<Value> = inputs
        .iter()
        .map(|(f, h)| serde_json::from_slice(&read(dir, f, h)).unwrap())
        .collect();
    let (l, o, n, t, k, r) = (&v[0], &v[1], &v[2], &v[3], &v[4], &v[5]);
    assert_eq!(r["ambient_tor_sha"], inputs[3].1);
    let thresholds = arr(&l["first_present"]);
    assert_eq!(thresholds, [3, 4, 4]);
    let layers: Vec<_> = l["loewy_layers"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x["total"].as_i64().unwrap())
        .collect();
    let defect = layers.iter().sum::<i64>();
    assert_eq!(defect, 329273);
    assert_eq!(l["defect"], defect);
    let beta = arr(&t["total_betti"]);
    assert_eq!(
        beta[0],
        arr(&l["matched_minimal_generators_by_tower"])
            .iter()
            .sum::<i64>()
    );
    assert_eq!(beta[0], 731105);
    assert_eq!(beta[1], 6128529);
    assert_eq!(
        beta.iter()
            .enumerate()
            .map(|(i, x)| if i % 2 == 0 { *x } else { -x })
            .sum::<i64>(),
        0
    );
    let dims: Vec<_> = o["cohomology"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| a["dimension"].as_i64().unwrap())
        .collect();
    assert_eq!(dims, [1, 11, 98, 583, 583, 98, 11, 1]);
    let image = arr(&n["cohomology_base_change_image_dimensions"]);
    assert_eq!(image, [0, 0, 0, 0, 0, 43, 0, 1]);
    let mut seen = BTreeSet::new();
    let mut dim = 0i64;
    let mut terms = 0usize;
    for a in r["relations"].as_array().unwrap() {
        let tower = a["tower"].to_string();
        let mu = arr(&a["mu"]);
        assert!(seen.insert(mu.clone()));
        let kt = k["towers"]
            .as_array()
            .unwrap()
            .iter()
            .find(|z| z["tower"] == tower)
            .unwrap();
        assert_eq!(a["lambda"], kt["generator"]);
        let rel = kt["linear_relations"]
            .as_array()
            .unwrap()
            .iter()
            .find(|z| z[0] == a["mu"])
            .unwrap();
        assert_eq!(rel[2], a["casimir_times_four"]);
        dim += rel[1].as_i64().unwrap();
        assert_eq!(a["raising_checks"], 5);
        assert_eq!(a["literal_casimir_check"], true);
        let file = format!("receipts/relations/{}", a["file"].as_str().unwrap());
        let b = read(dir, &file, a["sha256"].as_str().unwrap());
        let rows = std::str::from_utf8(&b).unwrap().lines().count() - 1;
        assert_eq!(rows as u64, a["terms"].as_u64().unwrap());
        terms += rows;
    }
    assert_eq!(seen.len(), 13);
    assert_eq!(dim, beta[1]);
    assert_eq!(k["upper_dimension"], dim);
    for mu in k["ordinary_583"].as_array().unwrap() {
        assert!(!seen.contains(&arr(mu)))
    }
    let notes = [
        (
            "../p05_117_origin_derived_20261209/vertex-comparison-zero.md",
            "ad55811ab3d5eccd6269a43b7c3370c1c42e51ed29060137814f8011a6946962",
        ),
        (
            "../p05_117_origin_raw_gauge_20261209/README.md",
            "7d15fdfbb7039792880d6280a305d942e6a7d32d950924b583743372a6f7df3c",
        ),
    ];
    for (f, h) in notes {
        read(dir, f, h);
    }
    println!("{}",serde_json::to_string_pretty(&json!({
"schema":"p05-117-scoped-origin-comparison-v1","scope":"characteristic zero, documented standalone-117 matched identifications; ordinary raw control separately",
"matched_tower_order":l["tower_order"],"first_present":thresholds,"matched_defect_length":defect,"defect_layers":layers,
"matched_cokernel_fibre":beta[0],"natural_null_kernel_to_vertex_kernel":{"rank":0,"proof":notes[0].0},
"matched_ambient_derived_fibre_betti":beta,"intrinsic_underived_kernel_dimension":Value::Null,"intrinsic_underived_kernel_upper_bound":dim,"highest_relation_tests_prepared":seen.len(),"signed_tensor_terms":terms,"actual_lift_residues_measured":0,
"raw_selected_origin_gauge_h3":Value::Null,"missing_presentation":notes[1].0,"ordinary_component_dims":dims,"ordinary_null_to_origin_image":image,
"nonnull_momentum_clarification":"the 256 states are at NONZERO NULL momentum, not at the vertex",
"parents_sha256":inputs.iter().chain(notes.iter()).map(|(f,h)|json!([f,h])).collect::<Vec<_>>()
})).unwrap())
}
