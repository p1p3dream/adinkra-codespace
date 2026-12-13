use serde_json::{Value as V, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, env, fs, path::Path};
fn hash(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn read(p: &Path) -> V {
    serde_json::from_slice(&fs::read(p).unwrap()).unwrap()
}
fn main() {
    let a: Vec<_> = env::args().collect();
    let p = Path::new(&a[1]);
    let hom = p.join("p05_117_excited128_hom_frame_20261209");
    let marked = p.join("p05_117_excited128_marked_frame_20261209/marked-vstar.json");
    let sheet = p.join("p05_117_excited128_sheet_audit_20261209/receipt.json");
    for (path, digest) in [
        (
            hom.join("SHA256SUMS"),
            "716687a12289629dea9a58343e9f2d399a22adc98eb58943762a739f325809f2",
        ),
        (
            marked.clone(),
            "1c19627fda79b737d6bb87190ae9000998ea315e4652f45769d879792e5e9f6b",
        ),
        (
            sheet.clone(),
            "f6a8191cb1dd9d9a0f28697eb651c94cfdc5dc8d82bbb2136ef4976bcec13cae",
        ),
    ] {
        assert_eq!(hash(&fs::read(path).unwrap()), digest);
    }
    for line in fs::read_to_string(hom.join("SHA256SUMS")).unwrap().lines() {
        let mut w = line.split_whitespace();
        let h = w.next().unwrap();
        let f = w.next().unwrap();
        assert_eq!(hash(&fs::read(hom.join(f)).unwrap()), h);
    }
    let atlas = read(&marked);
    let audit = read(&sheet);
    assert_eq!(audit["ordinary"]["pair"], json!([1, 0]));
    assert_eq!(audit["middle_and_scaling"]["at_mark_A"], -1);
    assert_eq!(
        audit["middle_and_scaling"]["negative_count_grid_doubled_mu"][0],
        json!([-5, [1, 3]])
    );
    let mut ids = BTreeSet::new();
    let mut sources = BTreeSet::new();
    let mut middle = Vec::new();
    let mut systems = 0;
    for (j, count) in [(0, 2), (2, 14), (4, 27), (6, 33), (8, 17)] {
        let mut n = 0;
        for line in fs::read_to_string(hom.join(format!("j{j}-index.jsonl")))
            .unwrap()
            .lines()
        {
            systems += 1;
            let r: V = serde_json::from_str(line).unwrap();
            let k = r["source"].as_i64().unwrap();
            let s = r["source_last_weight"].as_i64().unwrap();
            let g = r["geometry"].as_u64().unwrap();
            let q = r["maps"].as_u64().unwrap();
            assert!(r["det"].as_u64().unwrap() % 65521 != 0);
            assert_eq!(r["degree"], j);
            assert_eq!(
                atlas["branches"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .filter(|b| b["kind"] == k && b["source_last_weight"] == s)
                    .count(),
                1
            );
            assert!(sources.insert((j, g, k, s)));
            let sign = match s {
                1 => "p",
                -1 => "m",
                _ => panic!(),
            };
            if j == 8 {
                assert_eq!(g, 0);
                if q > 0 {
                    middle.push(json!([k, s, q]));
                }
            }
            for i in 0..q {
                assert!(ids.insert(format!("j{j}-g{g}-s{k}{sign}-k{i}")));
            }
            n += q;
        }
        assert_eq!(n, count);
    }
    assert_eq!(
        json!(middle),
        audit["roster"]["fixed_graph_odd_sheet_geometry0_middle"][0]
    );
    assert_eq!(ids.len(), 93);
    assert_eq!(systems, 72);
    let mut out = json!({"schema":"p05-10240-cross-artifact-admission-v1","systems":systems,"domain_ids":ids,"marked_input_twice_boost":-5,"marked_pole_counts":[1,3],"source_stage_only":true,"physical_rank":null});
    if let Some(path) = a.get(2) {
        let m = read(Path::new(path));
        let cs = m["columns"].as_array().unwrap();
        assert_eq!(cs.len(), 93);
        assert_eq!(
            cs.iter()
                .map(|x| x.as_str().unwrap().to_string())
                .collect::<BTreeSet<_>>(),
            ids
        );
        let rows = m["matrix"].as_array().unwrap();
        assert!(!rows.is_empty());
        assert!(rows.iter().all(|r| {
            r.as_array().unwrap().len() == 93
                && r.as_array()
                    .unwrap()
                    .iter()
                    .all(|v| v.as_u64().is_some_and(|x| x < 65521))
        }));
        out["joined_shape_binding"] = json!({"rows":rows.len(),"matrix_sha256":hash(&fs::read(path).unwrap()),"purpose":"source IDs and dimensions only; not the independent rank audit"});
        if let Some(audit_path) = a.get(3) {
            let independent = read(Path::new(audit_path));
            assert_eq!(
                independent["schema"],
                "p05-excited128-independent-maximal-minor-v1"
            );
            assert_eq!(independent["columns"], m["columns"]);
            assert_eq!(independent["rows"], m["rows"]);
            assert_eq!(independent["checked_cells"], rows.len() * 93);
            assert_eq!(m["prime"], 65521);
            let coords = m["rows"].as_array().unwrap();
            assert_eq!(coords.len(), rows.len());
            for v in coords {
                let [r, t, u, mask]: [u16; 4] = serde_json::from_value(v.clone()).unwrap();
                assert!(
                    r <= 4
                        && t < 256
                        && u < 256
                        && [1, 3].contains(&(r as u32 + 16 - mask.count_ones()))
                );
            }
            let check = &independent["producer_join_check"];
            assert_eq!(
                check["producer_join_sha"],
                out["joined_shape_binding"]["matrix_sha256"]
            );
            assert_eq!(check["producer_minor"]["minor_mod65521"], m["det_mod"]);
            assert_eq!(check["producer_minor"]["rank"], m["rank"]);
            assert_eq!(independent["maximal_minor"]["rank"], m["rank"]);
            let rank = m["rank"].as_u64().unwrap();
            assert!(
                rank <= 93
                    && m["det_mod"]
                        .as_u64()
                        .is_some_and(|v| (1..65521).contains(&v))
            );
            let d = p.join("p05_117_excited128_admission_20261209");
            let tr = p.join("p05_117_excited128_transport_20261209/receipts");
            let highest = read(&d.join("highest.json"));
            assert_eq!(highest["maps"], 93);
            assert_eq!(highest["character_sha"], audit["roster_sha"]);
            let mut signed = 0;
            let mut grade_audits = vec![];
            for (i, j) in [0, 2, 4, 6, 8].into_iter().enumerate() {
                let words = read(&d.join(format!("words{j}.json")));
                let inv = read(&tr.join(format!("j{j}-inverse.json")));
                let v = &inv["results"][0];
                let allpins = independent["numeric_receipts"].as_array().unwrap();
                let stack = m["reserve_parent_hashes"].is_array();
                assert_eq!(allpins.len(), if stack { 10 } else { 5 });
                let select = |tag: &str| -> &V {
                    let hits: Vec<_> = allpins
                        .iter()
                        .filter(|v| {
                            v[0] == j
                                && (!stack
                                    || v[5] == tag
                                    || (tag == "top" && v.as_array().unwrap().len() == 5))
                        })
                        .collect();
                    assert_eq!(hits.len(), 1);
                    hits[0]
                };
                let pins = select("top");
                assert_eq!(v["degree"], j);
                assert_eq!(pins[0], j);
                assert_eq!(v["full_inverse_pass"], true);
                assert_eq!(v["native_geometry_sha"], words["native"][0]["sha"]);
                assert_eq!(v["production_transport_sha"], pins[3]);
                assert_eq!(pins[2], m["parent_hashes"][i]);
                signed += words["terms"].as_u64().unwrap();
                grade_audits.push(json!({"grade":j,"native":v["native_geometry_sha"],"transport":pins[3],"matrix":pins[2],"numeric_audit":pins[1]}));
                if stack {
                    let q = select("reserve");
                    assert_eq!(q[2], m["reserve_parent_hashes"][i]);
                    assert_eq!(q[3], pins[3]);
                    for (tag, rec) in [("top", pins), ("reserve", q)] {
                        let b = fs::read(p.join(format!(
                            "p05_117_excited128_independent_audit_20261209/receipts/{tag}/j{j}.json"
                        )))
                        .unwrap();
                        assert_eq!(rec[1], hash(&b));
                    }
                    grade_audits.last_mut().unwrap()["reserve"] =
                        json!({"matrix":q[2],"numeric_audit":q[1]});
                }
            }
            out["source_stage_only"] = json!(false);
            out["physical_rank"] = json!(rank);
            out["verified_binding"] = json!({"independent_audit_sha256":hash(&fs::read(audit_path).unwrap()),"native_signed_coefficients":signed,"grades":grade_audits,"producer_minor_mod_65521":m["det_mod"],"second_minor_mod_65521":independent["maximal_minor"]["minor_mod65521"],"necessary_rows_only":true,"interpretation":if rank==93{"exclusion under documented standalone-117 matched-image identifications"}else{"inconclusive for membership"},"defect_lower_bound":if rank==93{5885+10240}else{5885}});
        }
    }
    println!("{}", serde_json::to_string(&out).unwrap());
}
