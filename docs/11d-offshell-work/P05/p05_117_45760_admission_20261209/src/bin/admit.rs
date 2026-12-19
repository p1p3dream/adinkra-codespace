use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, env, fs, path::Path};
fn h(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn raw(p: &Path) -> Vec<u8> {
    fs::read(p).unwrap()
}
fn doc(p: &Path) -> Value {
    serde_json::from_slice(&raw(p)).unwrap()
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 5);
    let s = &a[1];
    assert_eq!(s, "45760");
    let n = 128;
    let p = Path::new(&a[2]);
    let d = p.join("p05_117_45760_admission_20261209");
    let source_dir = p.join("p05_117_45760_independent_audit_20261209");
    let srcpath = source_dir.join("source-binding.json");
    let src = doc(&srcpath);
    let atlas = p.join("p05_117_second_excited128_marked_frame_20261209/marked-vstar.json");
    let mp = source_dir.join("mark.json");
    let mark = doc(&mp);
    assert_eq!(src["mark_sha"], h(&raw(&mp)));
    assert_eq!(src["atlas_sha"], mark["atlas_sha"]);
    assert_eq!(src["ordinary_sha"], mark["ordinary_sha"]);
    assert_eq!(
        src["abstract_reuse_sha"],
        h(&raw(&source_dir.join("abstract-reuse.json")))
    );
    assert_eq!(
        h(&raw(&mp)),
        "a2cdcc332fa3bdbe43dfdb68774ed264d7c77ec3ac8f29f0f45372594544cd51"
    );
    assert_eq!(mark["atlas_sha"], h(&raw(&atlas)));
    assert_eq!(mark["deck_even_dimension"], 128);
    assert_eq!(mark["ordinary_unit_pair"], json!([1, 0]));
    assert_eq!(mark["at_mark_input_sign"], -1);
    assert_eq!(mark["d1_d3_d5_exponents"], json!([-4, -2, 0]));
    assert_eq!(src["total_maps"], n);
    let hw = doc(&d.join("highest.json"));
    assert_eq!(hw["cases"].as_array().unwrap().len(), 108);
    assert_eq!(hw["maps"], n);
    assert_eq!(
        hw["cases"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|r| r["authenticated_prior_leaf"].is_string())
            .count(),
        72
    );
    let mat = doc(Path::new(&a[3]));
    let audit = doc(Path::new(&a[4]));
    let matrixsha = h(&raw(Path::new(&a[3])));
    assert_eq!(mat["prime"], 65521);
    assert_eq!(audit["columns"], mat["columns"]);
    assert_eq!(audit["rows"], mat["rows"]);
    let rows = mat["rows"].as_array().unwrap();
    let matrix = mat["matrix"].as_array().unwrap();
    assert_eq!(matrix.len(), rows.len());
    assert_eq!(audit["checked_cells"], n * rows.len());
    let mut sites = BTreeSet::new();
    for (r, v) in rows.iter().zip(matrix) {
        let x: [u16; 4] = serde_json::from_value(r.clone()).unwrap();
        assert!(sites.insert(x));
        assert!(
            x[0] <= 4
                && x[1] < 256
                && x[2] < 256
                && [1, 3].contains(&(x[0] as u32 + 16 - x[3].count_ones()))
        );
        let z = v.as_array().unwrap();
        assert_eq!(z.len(), n);
        assert!(z.iter().all(|c| c.as_u64().is_some_and(|v| v < 65521)));
    }
    let bindings = audit["numeric_receipts"].as_array().unwrap();
    let mut termcount = 0;
    let mut names = BTreeSet::new();
    for (i, j) in [0u64, 2, 4, 6, 8].into_iter().enumerate() {
        let g = &src["grades"][i];
        assert_eq!(g["grade"], j);
        assert_eq!(
            g["highest_index_sha"],
            h(&raw(&p
                .join("p05_117_second_excited128_hom_frame_20261209")
                .join(format!("j{j}-index.jsonl"))))
        );
        let z = doc(&d.join(format!("words{j}.json")));
        termcount += z["terms"].as_u64().unwrap();
        assert_eq!(z["native"][0]["sha"], g["native_tsv_sha"]);
        for id in z["native"][0]["map_ids"].as_array().unwrap() {
            assert!(names.insert(id.as_str().unwrap().to_string()));
        }
        let rr: Vec<_> = bindings.iter().filter(|r| r[0] == j).collect();
        assert!(!rr.is_empty());
        assert!(rr.iter().all(|r| r[3] == g["transport_sha"]));
        assert!(rr.iter().any(|r| r[2] == g["matrix_sha"]));
    }
    let ids = mat["columns"].as_array().unwrap();
    assert_eq!(ids.len(), n);
    assert_eq!(
        ids.iter()
            .map(|v| v.as_str().unwrap().to_string())
            .collect::<BTreeSet<_>>(),
        names
    );
    let c = &audit["producer_join_check"];
    assert_eq!(c["producer_join_sha"], matrixsha);
    let rank = mat["rank"].as_u64().unwrap();
    let determ = mat["det_mod"].as_u64().unwrap();
    assert_eq!(c["producer_minor"]["rank"], rank);
    assert_eq!(c["producer_minor"]["minor_mod65521"], determ);
    assert_eq!(audit["maximal_minor"]["rank"], rank);
    assert!((1..65521).contains(&determ));
    assert!(
        audit["maximal_minor"]["minor_mod65521"]
            .as_u64()
            .is_some_and(|n| (1..65521).contains(&n))
    );
    println!(
        "{}",
        json!({"representation":s,"dimension":n,"necessary_rows":rows.len(),"rank":rank,"checked_cells":n*rows.len(),"good_prime":65521,"minor":determ,"second_minor":audit["maximal_minor"]["minor_mod65521"],"source_sha256":h(&raw(&srcpath)),"joined_sha256":matrixsha,"independent_audit_sha256":h(&raw(Path::new(&a[4]))),"signed_source_terms":termcount,"verdict":if rank as usize==n{"excluded under documented standalone-117 matched-image identifications"}else{"unresolved"}})
    );
}
