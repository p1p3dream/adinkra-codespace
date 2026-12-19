use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, env, fs, path::Path};
fn h(x: &[u8]) -> String {
    format!("{:x}", Sha256::digest(x))
}
fn rd(p: &Path) -> (Value, String) {
    let x = fs::read(p).unwrap();
    (serde_json::from_slice(&x).unwrap(), h(&x))
}
fn n(x: &Value, k: &str) -> usize {
    x[k].as_u64().unwrap() as usize
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(
        a.len(),
        8,
        "HIGHEST_INDEX TRANSPORT_ROOT PRODUCTION_ROOT ORDINARY_RECEIPT ATLAS REUSE_RECEIPT REPRESENTATION"
    );
    let hd = Path::new(&a[1]);
    let td = Path::new(&a[2]);
    let pd = Path::new(&a[3]);
    let (ordinary, os) = rd(Path::new(&a[4]));
    let (atlas, ats) = rd(Path::new(&a[5]));
    let (reuse, rs) = rd(Path::new(&a[6]));
    assert_eq!(
        rs,
        "70d52c27e4645791bf61fcce67739d46c47e0737723a78da4fb1b60b824be86d"
    );
    let rep = a[7].as_str();
    let grades = match rep {
        "28798" => {
            assert_eq!(
                os,
                "a0b8b05620b25b726c8ff0d8fd329461d7b5fbe1b20c5e810c01c3220169ab7d"
            );
            assert_eq!(ordinary["normalized_pair"], json!({"im":0,"re":1}));
            [(1, 2), (3, 8), (5, 16), (7, 22)]
        }
        "58344" => {
            assert_eq!(
                os,
                "7f0f93e0bc5d8f41c90c39b41b4710c0bceb57f4cd1fec91c57194c4e3442988"
            );
            assert!(!ordinary.is_null());
            [(1, 4), (3, 16), (5, 30), (7, 38)]
        }
        _ => panic!("representation"),
    };
    if rep == "28798" {
        assert_eq!(
            atlas["signed_ambient_probe"],
            json!([[[6, 6, 2, 6, 2, 6], ["1", "0", "1"]]])
        );
    } else {
        assert_eq!(
            atlas["signed_normalized_native_mark"],
            json!([[6, 6, 6], [2, 3, 4, 6], -1])
        );
        assert_eq!(atlas["deck_even_direct_counts"], json!([1, 3]));
    }
    let total: usize = grades.iter().map(|x| x.1).sum();
    let mut grade = vec![];
    for (j, nn) in grades {
        let path = hd.join(format!("j{j}-index.jsonl"));
        let index = fs::read(path).unwrap();
        let rr = reuse["cases"]
            .as_array()
            .unwrap()
            .iter()
            .find(|v| v["representation"] == rep && v["j"] == j)
            .unwrap();
        assert_eq!(rr["index_sha"], h(&index));
        let mut expected = BTreeMap::new();
        for l in std::str::from_utf8(&index).unwrap().lines() {
            let v: Value = serde_json::from_str(l).unwrap();
            assert_eq!(v["degree"], j);
            let g = n(&v, "geometry");
            let k = n(&v, "source");
            let d = n(&v, "det");
            assert!((1..65521).contains(&d));
            for m in 0..n(&v, "maps") {
                let id = format!("j{j}-g{g}-s{k}-k{m}");
                assert!(
                    expected
                        .insert(id, (g, v["sha"].as_str().unwrap().to_string()))
                        .is_none()
                );
            }
        }
        assert_eq!(expected.len(), nn);
        let dir = if td.join(format!("j{j}/inverse.json")).exists() {
            td.join(format!("j{j}"))
        } else {
            td.join(format!("transport/j{j}"))
        };
        let (native, nsha) = rd(&td.join(format!("native/j{j}-native.json")));
        let ntsv = fs::read(td.join(format!("native/j{j}-native.tsv"))).unwrap();
        assert_eq!(native["sha"], h(&ntsv));
        assert_eq!(native["degree"], j);
        assert_eq!(native["prime"], 65521);
        let mut seen = BTreeMap::new();
        for x in native["maps"].as_array().unwrap() {
            let id = x["map_id"].as_str().unwrap();
            let (g, k) = &expected[id];
            assert_eq!(x["highest_sha"], *k);
            assert_eq!(x["epsilon"], if *g == 0 { 1 } else { -1 });
            assert!(n(x, "terms") > 0);
            assert!(seen.insert(id.to_string(), n(x, "terms")).is_none());
        }
        assert!(seen.keys().eq(expected.keys()));
        assert_eq!(
            n(
                &native,
                "native_gamma_trace_p_and_chirality_entries_checked"
            ),
            seen.values().sum::<usize>()
        );
        let (inv, ish) = rd(&dir.join("inverse.json"));
        let t = fs::read(dir.join("transport.tsv")).unwrap();
        let r = inv["results"].as_array().unwrap();
        assert_eq!(r.len(), 1);
        let r = &r[0];
        assert_eq!(r["degree"], j);
        assert_eq!(r["full_inverse_pass"], true);
        assert_eq!(r["native_geometry_sha"], native["sha"]);
        assert_eq!(r["production_transport_sha"], h(&t));
        let (m, msh) = rd(&if rep == "28798" {
            pd.join(format!("j{j}/full/matrix.json"))
        } else {
            pd.join(format!("j{j}/matrix.json"))
        });
        assert_eq!(m["transport_sha"], h(&t));
        assert_eq!(m["columns"], json!(expected.keys().collect::<Vec<_>>()));
        grade.push(json!({"grade":j,"maps":nn,"highest_index_sha":h(&index),"native_manifest_sha":nsha,"native_tsv_sha":h(&ntsv),"transport_inverse_sha":ish,"transport_sha":h(&t),"matrix_sha":msh}));
    }
    println!(
        "{}",
        json!({"schema":"p05-higher-odd-towers-source-binding-v1","grades":grade,"representation":rep,"ordinary_sha":os,"atlas_sha":ats,"literal_mark_checked":true,"abstract_equivalence_sha":rs,"total_maps":total,"scope":"highest index and independent actual native inverse transport admission, not physical arithmetic"})
    );
}
