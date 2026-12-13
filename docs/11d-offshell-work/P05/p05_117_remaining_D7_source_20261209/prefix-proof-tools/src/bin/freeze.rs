use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{fs, path::Path};
const P: u64 = 65521;
fn hash(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn read(root: &Path, path: &str, expected: &str) -> Value {
    let b = fs::read(root.join(path)).unwrap();
    assert_eq!(hash(&b), expected, "{path}");
    serde_json::from_slice(&b).unwrap()
}
fn n(v: &Value) -> u64 {
    v.as_u64().unwrap()
}
fn main() {
    let s = std::env::args().nth(1).unwrap();
    let r = Path::new(&s);
    let get =
        |name: &str, h: &str| read(r, &format!("retained-parallel-evaluation/ledger/{name}"), h);
    let o = get(
        "accepted-through-8.json",
        "2799893398d3deb36a621d7d67734b7f6bd789cf28308adeeb3cfa1fc094915d",
    );
    let p9 = get(
        "row9-substitution.json",
        "33b6d209e508037adaf09b8c02bfa90ec5a4ee679a8f6ad71e7bff41939d9693",
    );
    let pins = [
        "0c7c635c318a8c645a66229de93c003c1f23030a455dc57fac9ba4ae75bcdeba",
        "9b6924579e49bda276e43a7b60616c57f649c1fbc9f17c545bfaa3bacc5a67ac",
        "9a42cd818c7fab95e7c025f65f0db10746cae94319c28ee6215681f73bd54b9d",
    ];
    let f = read(
        r,
        "prefix-proof-tools/observation-families.json",
        "850e30aee3c4fae51a9bec4cb1c585691129d5b24e18ec7bf896208bb4229d6c",
    );
    let mut orig = [0u64; 13];
    let mut beta = vec![];
    let mut evidence = vec![];
    let mut leading_minor = 1;
    for i in 0..13 {
        let key = format!("row{i}");
        let col = format!("beta{i}");
        let row = if i < 9 {
            o[&key].clone()
        } else if i == 9 {
            json!({"known_lower":p9["lower"],"raw_signed_b9":p9["raw"],"beta9":p9["beta"]})
        } else {
            let ed = get(&format!("row{i}-admitted.json"), pins[i - 10]);
            assert_eq!(ed["accepted_prefix_length"], i + 1);
            if i > 10 {
                assert_eq!(ed["predecessor_prefix_sha"], pins[i - 11]);
            }
            let u = &ed[&key];
            assert_eq!(
                n(&u["known_lower"]),
                (n(&u["constant"]) + n(&u["producer_residual"])) % P
            );
            u.clone()
        };
        let b = n(&row[&col]);
        let raw = n(&row[format!("raw_signed_b{i}")]);
        let lo = if i == 0 { 0 } else { n(&row["known_lower"]) };
        let diag = n(&f["rows"][i]["diagonal"]);
        assert_eq!(raw, (lo + b * diag) % P);
        assert_eq!(diag * n(&f["rows"][i]["inverse"]) % P, 1);
        leading_minor = leading_minor * diag % P;
        beta.push(b);
        for j in 0..13 {
            let w = n(&f["monic_basis"][i][j]);
            if j > i {
                assert_eq!(w, 0)
            }
            if i == j {
                assert_eq!(w, 1)
            }
            orig[j] = (orig[j] + b * w) % P;
        }
        evidence.push(json!([i, raw, lo, diag, b, 0]));
    }
    assert_eq!(leading_minor, 61590);
    let alpha = read(
        r,
        "column15-reduction/c14-retained-adjustment.json",
        "b579d22d0c988e40924a7f85bf20e5a5305606790186086a4f3f8889a50e3eb5",
    );
    assert_eq!(alpha["rows_cancelled"], 13);
    println!("{}",serde_json::to_string_pretty(&json!({"prime":P,"retained":13,"monic_beta":beta,"subtract_original_weights":orig,"additive_c14_original_weights":alpha["prefix_coefficients"],"leading_minor":leading_minor,"checks_index_raw_lower_diagonal_beta_residual":evidence,"prefix12_sha":pins[2],"scope":"retained elimination fixed before held-out evaluation; no held-out response or minor increase"})).unwrap());
}
