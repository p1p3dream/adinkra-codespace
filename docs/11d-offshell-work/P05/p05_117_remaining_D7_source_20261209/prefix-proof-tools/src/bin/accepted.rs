// Re-derive all monic coefficients from raw responses authenticated separately.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{env, fs};
fn pin(p: &str, h: &str) -> Value {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    serde_json::from_slice(&b).unwrap()
}
fn vv(v: &Value) -> Vec<u64> {
    serde_json::from_value(v.clone()).unwrap()
}
const P: u64 = 65521;
fn dot(a: &[u64], b: &[u64]) -> u64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum::<u64>() % P
}
fn main() {
    let a: Vec<_> = env::args().collect();
    let f = pin(
        &a[1],
        "850e30aee3c4fae51a9bec4cb1c585691129d5b24e18ec7bf896208bb4229d6c",
    );
    let old = pin(
        &a[2],
        "2799893398d3deb36a621d7d67734b7f6bd789cf28308adeeb3cfa1fc094915d",
    );
    let root = &a[3];
    let mut b = vec![];
    let mut raw = vec![];
    let mut sources = vec![];
    for i in 0..9 {
        let (path, h) = match i {
            0 => (
                format!("{root}/row0-terminal-evaluation/receipt.json"),
                "7670dd8d5197ed544ff7281b92f44e10611c2d82861c64f47e7bd61f86032c45",
            ),
            1 => (
                format!("{root}/row1-terminal-evaluation/receipt.json"),
                "1fe83bbd58359f9d08e11e8a5f1c9fbdd7864c80bb6b71e1374c6237670a35d0",
            ),
            2 => (
                format!("{root}/row2-terminal-evaluation/receipt.json"),
                "89e38e2bcf0c195077698678eed8ec4edc73835293dfe84e66c99e1fe8fc4662",
            ),
            7 => (
                format!("{root}/row7-terminal-evaluation/receipt.json"),
                "10f5e5bb42520349329b113f4d8864983e93010c0fc95e057c5954265c4f58e3",
            ),
            _ => {
                let fixed = [
                    "b2410c6adf114c5d4bfa03dfd8c988e15d07c47178caade77aaab4d2eb2f4b31",
                    "bb6261cfe084ea5fc51c9a4088de99d76bf5903f3f3e974384136186138163d2",
                    "6061a18b0c2afa51f3469978e27b015cf456cb9b4f70b4dddbc3a37ed1ff6b77",
                    "4513740bbe0f10860d4f06573de0942a46eb7442dedc5b3bfddc5364a0b584c9",
                    "unused",
                    "fc16d15653a3688900d5a88783edf3c2b6a9a848ef73bab12690d233d0c2e327",
                ];
                (
                    format!("{root}/retained-parallel-evaluation/row{i}/physical-receipt.json"),
                    fixed[i - 3],
                )
            }
        };
        let r = pin(&path, h);
        let x = r["normalized_ell"].as_u64().unwrap();
        let row = &f["rows"][i];
        assert_eq!(row["freedoms"], 0);
        let m = vv(&row["monic_particular"]);
        let l = dot(&m, &b);
        let v = (x + P - l) % P * row["inverse"].as_u64().unwrap() % P;
        b.push(v);
        assert_eq!(old[format!("row{i}")][format!("beta{i}")], v);
        raw.push(x);
        sources.push(h);
    }
    for i in 0..9 {
        assert_eq!(dot(&vv(&f["rows"][i]["monic_particular"]), &b), raw[i]);
    }
    let p9 = dot(&b, &vv(&f["rows"][9]["monic_particular"]));
    let n9 = dot(&b, &vv(&f["rows"][9]["monic_kernel"][0]));
    assert_eq!(old["row9"]["base_lower"], p9);
    assert_eq!(old["row9"]["kernel_responses"], json!([n9]));
    let mut w = vec![0; 13];
    for (j, &z) in b.iter().enumerate() {
        for (k, o) in vv(&f["monic_basis"][j]).iter().enumerate() {
            w[k] = (w[k] + z * o) % P;
        }
    }
    assert_eq!(
        w.iter().map(|&x| (P - x) % P).collect::<Vec<_>>(),
        vv(&old["additive_old_weights"])
    );
    println!("{}",serde_json::to_string_pretty(&json!({"raw":raw,"beta":b,"residuals":vec![0;9],"known_prefix":9,"physical_receipts":sources,"row9_old_weight_original":w,"row9_lower_particular":p9,"row9_lower_kernel_coefficient":n9,"rank_lower_bound":14})).unwrap());
}
