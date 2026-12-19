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
    assert_eq!(s, "157696");
    let n = 139;
    let p = Path::new(&a[2]);
    let d = p.join("p05_117_157696_admission_20261209");
    let source_dir = p.join("p05_117_157696_independent_audit_20261209");
    let srcpath = source_dir.join("source-binding.json");
    let src = doc(&srcpath);
    let atlas = p.join("p05_117_third_excited128_marked_frame_20261209/marked-vstar.json");
    let mp = source_dir.join("mark.json");
    let mark = doc(&mp);
    assert_eq!(src["mark_sha"], h(&raw(&mp)));
    assert_eq!(src["atlas_sha"], mark["atlas_sha"]);
    assert_eq!(src["ordinary_sha"], mark["ordinary_sha"]);
    assert_eq!(
        src["abstract_reuse_sha"],
        h(&raw(&source_dir.join("abstract-reuse.json")))
    );
    
    assert_eq!(h(&raw(&atlas)),"703571d87e75725dc1db06501e48cc38e5ebcb9a48f8044e1e1cce6cee58f84a");
    let cmp=p.join("p05_117_third_excited128_marked_preflight_20261209/mark.json");
    assert_eq!(h(&raw(&cmp)),"d0d46fdd9c9e05230226e3c25876dc5dcd26f24504475faa09d6b8b679cf1967");let cm=doc(&cmp);
    assert_eq!(cm["boost_doubled"],-9);assert_eq!(cm["prefactor_doubled"],-1);
    assert_eq!(cm["signed_native"],mark["marked_native_tensor"]);
    assert_eq!(cm["positive_d1_d3_d5"],mark["d1_d3_d5_exponents"]);
    assert_eq!(mark["atlas_sha"], h(&raw(&atlas)));
    assert_eq!(mark["deck_even_dimension"], n);
    assert_eq!(mark["ordinary_unit_pair"], json!([1, 0]));
    assert_eq!(mark["at_mark_input_sign"], -1);
    assert_eq!(mark["d1_d3_d5_exponents"], json!([-4, -2, 0]));
    assert_eq!(src["total_maps"], n);
    let hp=p.join("p05_117_28798_58344_admission_20261209/next-157696-highest-audit.json"); assert_eq!(h(&raw(&hp)),"908b4446c8fe2d2fb69fe1c49ef549e5ef7348a56a71a2393e4731696b4f0ff1"); let hw=doc(&hp);
    assert_eq!(hw["cases"].as_array().unwrap().len(), 144);
    assert_eq!(hw["maps"], n);
    assert_eq!(
        hw["cases"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|r| r["authenticated_prior_leaf"].is_string())
            .count(),
        108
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
                .join("p05_117_third_excited128_hom_frame_20261209")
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
    let op=p.join("p05_117_third_excited128_hom_frame_20261209/ordinals.tsv");assert_eq!(h(&raw(&op)),"d6bba3d6b2ddd00d0e1381b98e42db6b8a50a06bd5ffbfea5e891825b79bc3cb");
    let ord=fs::read_to_string(&op).unwrap();let mut permutation=Vec::new();for(i,line) in ord.lines().skip(1).enumerate(){let v=line.split('\t').collect::<Vec<_>>();assert_eq!(v[0].parse::<usize>().unwrap(),i);permutation.push(ids.iter().position(|u|u==v[2]).unwrap());}assert_eq!(permutation.len(),n);assert_eq!(permutation.iter().collect::<BTreeSet<_>>().len(),n);
    let c = &audit["producer_join_check"];
    assert_eq!(c["producer_join_sha"], matrixsha);
    let rank = mat["rank"].as_u64().unwrap();
    assert_eq!(rank as usize,n,"separation not complete"); let determ = mat["det_mod"].as_u64().unwrap();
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
        json!({"representation":s,"dimension":n,"necessary_rows":rows.len(),"rank":rank,"checked_cells":n*rows.len(),"good_prime":65521,"minor":determ,"second_minor":audit["maximal_minor"]["minor_mod65521"],"source_sha256":h(&raw(&srcpath)),"joined_sha256":matrixsha,"independent_audit_sha256":h(&raw(Path::new(&a[4]))),"chart_ordinal_to_matrix_column":permutation,"signed_source_terms":termcount,"verdict":if rank as usize==n{"excluded under documented standalone-117 matched-image identifications"}else{"unresolved"}})
    );
}
