// Reads sealed artifacts only. Never starts or resumes the physical runner.
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{env, fs, path::Path};
const P: u64 = 65521;
const TICKET: &str = "b579d22d0c988e40924a7f85bf20e5a5305606790186086a4f3f8889a50e3eb5";
const PREFLIGHT: &str = "8775fdd3c91d08ce5d4ca604ef9e5a69cda1cdf7930229f36da1114257fe9b41";
fn file(p: &Path) -> Vec<u8> {
    assert!(fs::symlink_metadata(p).unwrap().file_type().is_file());
    fs::read(p).unwrap()
}
fn digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}
fn read(p: &Path, s: &str) -> Value {
    let b = file(p);
    assert_eq!(digest(&b), s, "hash mismatch: {}", p.display());
    serde_json::from_slice(&b).unwrap()
}
fn s(v: &Value) -> &str {
    v.as_str().unwrap()
}
fn n(v: &Value) -> u64 {
    v.as_u64().unwrap()
}
fn verdict(res: u64) -> (u64, u64) {
    assert!(res < P);
    let det = 61590 * res % P;
    (det, if det != 0 { 14 } else { 13 })
}
fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(
        args.len(),
        6,
        "usage: site1401_admit RUN_DIR INDEPENDENT_PANEL_DIR AUTH_SHA FINAL_SHA ADMISSION_SHA"
    );
    let run = Path::new(&args[1]);
    let panel = Path::new(&args[2]);
    let panelcheck = read(
        &panel.join("retained-audit/thirteen-row-audit.json"),
        "bb4c828f863e75b79f00cc7e734e8cdc7b26563dc1eaa3fcf7dacca7dcecaeed",
    );
    let wit = read(
        &panel.join("witness14/witness-audit.json"),
        "f0f3f54129cef57b242a694494e560974517e1c6a879419e64325e5721e75753",
    );
    let site = json!([1, 120, 30, 32703]);
    assert_eq!(wit["probe"], site);
    assert_eq!(wit["value"], "-128");
    assert_eq!(wit["retained"], json!(vec!["0"; 13]));
    let tick = read(&run.join("thirteen-row.json"), TICKET);
    assert_eq!(tick["rows_cancelled"], 13);
    assert_eq!(tick["new_column_coefficient"], 1);
    assert_eq!(tick["next_undetermined"], Value::Null);
    let lower = read(
        &run.join("lower-actual.json"),
        "c5986291083f9d72e2da61de1e0e5c312a47a75570ed17e9cba581c8ab2d4083",
    );
    assert_eq!(lower["site"], site);
    assert_eq!(lower["ticket"], TICKET);
    assert_eq!(lower["weights"], panelcheck["normalized_column"]);
    assert_eq!(lower["weights"], tick["prefix_coefficients"]);
    let auth = read(&run.join("explicit-authorization.json"), &args[3]);
    let adm = read(&run.join("admission.json"), &args[5]);
    for v in [&adm, &auth] {
        assert_eq!(v["site"], site);
        assert_eq!(v["index"], 1401);
        assert_eq!(v["ticket_sha"], TICKET);
        assert_eq!(
            v["scope"],
            "one candidate x14 normalized necessary-pole read"
        );
    }
    assert_eq!(auth["owner"], "root");
    assert_eq!(auth["candidate_preflight_sha"], PREFLIGHT);
    assert_eq!(adm["authorization_sha"], args[3]);
    assert_eq!(
        String::from_utf8(file(&run.join("candidate-final.digest")))
            .unwrap()
            .trim(),
        args[4]
    );
    let x = read(&run.join("candidate-final.json"), &args[4]);
    assert_eq!(x["ticket"], TICKET);
    assert_eq!(x["binding"], args[5]);
    assert_eq!(x["site"], site);
    assert_eq!(x["index"], 1401);
    assert_eq!(x["prime"], P);
    assert_eq!(x["ell_order"], -2);
    assert_eq!(x["recipe"], "120-C35-2");
    let f = read(&run.join("mixed-fold.json"), s(&x["mixed_fold"]));
    assert_eq!(f["binding"], args[5]);
    assert_eq!(f["site"], site);
    let lo = read(&run.join("lower-fold-receipt.json"), s(&f["lower_fold"]));
    assert_eq!(lo["binding"], f["binding"]);
    assert_eq!(lo["site"], site);
    assert_eq!(lo["ticket"], TICKET);
    assert_eq!(
        lo["map_manifest"],
        "c5986291083f9d72e2da61de1e0e5c312a47a75570ed17e9cba581c8ab2d4083"
    );
    let raw = read(
        &run.join("raw-column/fold/fold-sealed.json"),
        s(&f["raw_fold"]),
    );
    assert_eq!(raw["binding"]["site"], site);
    assert_eq!(raw["binding"]["factor"], 64936);
    assert_eq!(raw["fixture_only"], false);
    let pr = read(&run.join("candidate-price.json"), s(&x["price"]));
    assert_eq!(f["keys"], x["keys"]);
    assert_eq!(pr["keys"], x["keys"]);
    assert_eq!(pr["mixed_fold"], x["mixed_fold"]);
    assert_eq!(pr["binding"], x["binding"]);
    assert_eq!(pr["support_status"], x["support_status"]);
    assert_eq!(pr["performed_visits"], 0);
    assert_eq!(pr["hybrid"], x["hybrid_visits"]);
    assert_eq!(pr["site"], site);
    let res = n(&x["signed"]);
    let status = s(&x["support_status"]);
    match status {
        "evaluatable" => {
            assert_eq!(x["literal_signed"], res);
            let t = read(
                &run.join("terminal/receipt.json"),
                s(&x["terminal_receipt"]),
            );
            assert_eq!(
                t,
                read(&run.join("terminal/audit.json"), s(&x["native_audit"]))
            );
            assert_eq!(t["signed"], res);
            let (mut end, mut sum, mut literal, mut hybrid) = (0, 0, 0, 0);
            for part in x["literal_audit"].as_array().unwrap() {
                assert_eq!(part["lo"], end);
                let chk = read(
                    &run.join(format!("literal-blocks/{end:08}.json")),
                    s(&part["checkpoint_sha"]),
                );
                for k in ["lo", "hi", "signed", "literal"] {
                    assert_eq!(part[k], chk[k]);
                }
                assert_eq!(chk["binding"], x["binding"]);
                assert_eq!(chk["fold"], x["mixed_fold"]);
                let hi = n(&part["hi"]);
                assert!(hi > end && n(&part["signed"]) < P);
                end = hi;
                sum = (sum + n(&part["signed"])) % P;
                literal += n(&part["literal"]);
                hybrid += n(&part["hybrid"]);
            }
            assert!(end > 0);
            assert_eq!(end, n(&x["keys"]));
            assert_eq!(sum, res);
            assert_eq!(t["keys"], end);
            assert_eq!(x["literal_visits"], literal);
            assert_eq!(x["hybrid_visits"], hybrid);
            assert_eq!(t["literal"], literal);
            assert_eq!(t["hybrid"], hybrid);
        }
        "zero_canceled" | "zero_no_seed_support" => {
            assert_eq!(res, 0);
            assert_eq!(x["literal_signed"], Value::Null);
            assert_eq!(x["terminal_receipt"], Value::Null);
            assert_eq!(x["native_audit"], Value::Null);
            assert_eq!(x["literal_visits"], 0);
            assert_eq!(x["hybrid_visits"], 0);
            assert_eq!(x["literal_audit"], json!([]));
            assert_eq!(n(&x["keys"]) == 0, status == "zero_canceled");
            assert!(!run.join("terminal/receipt.json").exists());
        }
        _ => panic!("unrecognized support class"),
    }
    let (det, rank) = verdict(res);
    println!(
        "{}",
        json!({"retained_ticket":TICKET,"physical_final_sha":args[4],"support":status,"site":site,"modulus":P,"signed_normalized_response":res,"appended_minor":det,"certified_rank_at_least":rank,"rational_kernel_dimension_at_most":15-rank,"vertex_membership_decided":false})
    );
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rules() {
        assert_eq!(verdict(0), (0, 13));
        assert_eq!(verdict(1), (61590, 14));
        assert_eq!(verdict(P - 1), (3931, 14));
    }
    #[test]
    #[should_panic]
    fn noncanonical() {
        verdict(P);
    }
}
