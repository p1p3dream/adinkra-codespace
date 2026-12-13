use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, fs};
fn hash(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    let mut maps = vec![];
    let mut pins = vec![];
    let mut n = 0;
    for (file, sha, len) in [
        (
            "0-560.json",
            "01430c2c601b59e6a758f3e241ce19eb1427f6e1481d09e0b53216032aa77e68",
            3,
        ),
        (
            "0-144.json",
            "9f708f6257a15087b748acdb9eae94dd74092536fd145579e192ec0bb479aaab",
            2,
        ),
        (
            "1-560.json",
            "4994cbbfc0bb3b41805c59cfd5c8cec4721503baf7c1556ef73728f287b9558e",
            5,
        ),
        (
            "1-144.json",
            "db15ea8ea5b1df65408a3505c750b54faaecdcd776121e33a8a2dbdf902e2668",
            2,
        ),
    ] {
        let raw = fs::read(format!("{}/{file}", a[1])).unwrap();
        assert_eq!(hash(&raw), sha);
        let r: Value = serde_json::from_slice(&raw).unwrap();
        assert_eq!(r["prime"], 65521);
        assert_eq!(r["c_mod65521"], 41224);
        let v = r["maps"].as_array().unwrap();
        assert_eq!(v.len(), len);
        pins.push([file, sha]);
        let eps = if file.starts_with('0') { 1 } else { -1 };
        for m in v {
            assert_eq!(m["epsilon"], eps);
            let mut q = BTreeMap::<u16, Vec<Value>>::new();
            let mut prev = None;
            for x in m["entries"].as_array().unwrap() {
                let key: [u16; 4] = serde_json::from_value(x[0].clone()).unwrap();
                let [mask, a, b, s] = key;
                let val = x[1].as_u64().unwrap();
                assert_eq!(mask.count_ones(), 6);
                assert!(a < b && b <= 10 && s < 32 && (1..65521).contains(&val));
                assert!(prev.is_none_or(|k| k < key));
                prev = Some(key);
                q.entry(mask)
                    .or_default()
                    .push(json!([a, b, s, val.to_string(), "0", "1"]));
                n += 1;
            }
            let sextets: Vec<_> = q
                .into_iter()
                .map(|(mask, e)| json!({"sextet_mask":mask,"epsilon":eps,"entries":e}))
                .collect();
            maps.push(json!({"map_id":m["map_id"],"input_id":"pinned-vstar","epsilon":eps,"sextets":sextets}));
        }
    }
    assert_eq!((maps.len(), n), (12, 528218));
    println!(
        "{}",
        json!({"schema":"p05-1408-j6-vstar-native-good-prime-v1","prime":65521,"c_mod65521":41224,"abstract_charge_half":1,"coefficient_scope":"residues only; local graph lifts exist; strings are modular adapter fields, not claimed characteristic-zero fractions","pins":pins,"term_count":n,"maps":maps})
    );
}
