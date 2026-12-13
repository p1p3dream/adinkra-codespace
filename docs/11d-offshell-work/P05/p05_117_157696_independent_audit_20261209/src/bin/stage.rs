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
        6,
        "HIGHEST_INDEX TRANSPORT_ROOT PRODUCTION_ROOT MARK_RECEIPT ABSTRACT_REUSE"
    );
    let hd = Path::new(&a[1]);
    let td = Path::new(&a[2]);
    let pd = Path::new(&a[3]);
    let (sheet, ss) = rd(Path::new(&a[4]));
    assert_eq!(
        ss,
        "820cc8d3c64d4e8bcb27ae27620e5bf0af2141cb0ee4e0c27598b9b353e80a59"
    );
    assert_eq!(sheet["deck_even_dimension"], 139);
    let (reuse, reuse_sha) = rd(Path::new(&a[5]));
    assert_eq!(
        reuse_sha,
        "35f98abcf7fb13217cdad608a96159ccd4ab7b8c897600a08982713924e8d00f"
    );
    assert_eq!(reuse["physical_reads"], 0);
    let mut grade = vec![];
    for (j, nn) in [(0, 2), (2, 14), (4, 34), (6, 56), (8, 33)] {
        let path = hd.join(format!("j{j}-index.jsonl"));
        let index = fs::read(path).unwrap();
        let mut expected = BTreeMap::new();
        for l in std::str::from_utf8(&index).unwrap().lines() {
            let v: Value = serde_json::from_str(l).unwrap();
            assert_eq!(v["degree"], j);
            let g = n(&v, "geometry");
            let k = n(&v, "source");
            let d = n(&v, "det");
            assert!((1..65521).contains(&d));
            if j == 8 {
                assert_eq!(g, 0);
            }
            let sign = match v["source_last_weight"].as_i64().unwrap() {
                1 => 'p',
                -1 => 'm',
                _ => panic!(),
            };
            for m in 0..n(&v, "maps") {
                let id = format!("j{j}-g{g}-s{k}{sign}-k{m}");
                assert!(
                    expected
                        .insert(id, (g, v["sha"].as_str().unwrap().to_string()))
                        .is_none()
                );
            }
        }
        assert_eq!(expected.len(), nn);
        let dir = td.join(format!("j{j}"));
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
        let (m, msh) = rd(&pd.join(format!("j{j}/matrix.json")));
        assert_eq!(m["transport_sha"], h(&t));
        assert_eq!(m["columns"], json!(expected.keys().collect::<Vec<_>>()));
        grade.push(json!({"grade":j,"maps":nn,"highest_index_sha":h(&index),"native_manifest_sha":nsha,"native_tsv_sha":h(&ntsv),"transport_inverse_sha":ish,"transport_sha":h(&t),"matrix_sha":msh}));
    }
    let total: usize = grade.iter().map(|v| n(v, "maps")).sum();
    assert_eq!(total, 139);
    assert_eq!(sheet["deck_even_dimension"], total);
    println!(
        "{}",
        json!({"schema":"p05-157696-source-binding-v1","grades":grade,"mark_sha":ss,"abstract_reuse_sha":reuse_sha,"ordinary_sha":sheet["ordinary_sha"],"atlas_sha":sheet["atlas_sha"],"total_maps":total,"scope":"highest index and independent actual native inverse transport admission, not physical arithmetic"})
    );
}
