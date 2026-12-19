use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, env, fs};
fn read(p: &str, s: &str) -> Value {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), s);
    serde_json::from_slice(&b).unwrap()
}
fn dot(a: &Value, b: &Value, x: &Value, y: &Value) -> (i64, i64) {
    let pack = |a: &Value, b: &Value| {
        let mut m = BTreeMap::<i64, (i64, i64)>::new();
        for (k, v) in [a, b].into_iter().enumerate() {
            for row in v.as_array().unwrap() {
                let p = m.entry(row[0].as_i64().unwrap()).or_default();
                let z = row[1].as_i64().unwrap();
                if k == 0 { p.0 = z } else { p.1 = z }
            }
        }
        m
    };
    let l = pack(a, b);
    let r = pack(x, y);
    l.iter()
        .filter_map(|(i, &(a, b))| r.get(i).map(|&(x, y)| (a * x - b * y, a * y + b * x)))
        .fold((0, 0), |(a, b), (x, y)| (a + x, b + y))
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 4);
    let ms = "8448186741af32af9eac54eba8a72304c11990b665d5d2e817319d37273479dc";
    let ts = "a0b8b05620b25b726c8ff0d8fd329461d7b5fbe1b20c5e810c01c3220169ab7d";
    let fs = "7f0f93e0bc5d8f41c90c39b41b4710c0bceb57f4cd1fec91c57194c4e3442988";
    let m = read(&a[1], ms);
    let t = read(&a[2], ts);
    let f = read(&a[3], fs);
    assert_eq!(
        m["cases"][0]["normalized_native"],
        json!([[[6, 6, 6, 2, 6, 2, 6], ["1", "0", "1"]]])
    );
    assert_eq!(
        m["cases"][1]["normalized_native"],
        json!([[[6, 6, 6, 6, 2, 3, 4, 6], ["-1", "0", "1"]]])
    );
    let x = &t["ordinary_equation_first_normal"];
    let y = &t["ordinary_equation_detector"];
    assert_eq!(
        dot(&x["numerator_re"], &x["numerator_im"], &y["re"], &y["im"]),
        (4, 0)
    );
    assert_eq!(
        dot(
            &f["field_numerators"][0],
            &f["field_numerators"][1],
            &f["detector_numerators"][0],
            &f["detector_numerators"][1]
        ),
        (8, 0)
    );
    assert_eq!(f["first_normal_equation_multiple"], 2);
    assert_eq!(m["boost"], -5);
    assert_eq!(m["mark_A"], -1);
    assert_eq!(m["positive_count_1_3_5_powers"], json!([-4, -2, 0]));
    println!(
        "{}",
        json!({"schema":"p05-91-181-independent-ordinary-audit-v1","marked_source":ms,"tt_comparator":ts,"form_comparator":fs,"ordinary_pairings":[1,1],"outer_momentum_factors":[1,1],"unit_signed_contractions":[1,1],"raw_count_powers":[-4,-2,0],"direct_odd_deck_factor":1,"physical_reads":0})
    );
}
