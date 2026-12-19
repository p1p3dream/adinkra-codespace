use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{fs, path::Path};
const P: u64 = 65521;
fn pin(p: &Path, s: &str) -> Value {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), s);
    serde_json::from_slice(&b).unwrap()
}
fn n(x: &Value) -> u64 {
    let a = x.as_u64().unwrap();
    assert!(a < P);
    a
}
fn m(a: u64, b: u64) -> u64 {
    a * b % P
}
fn sub(a: u64, b: u64) -> u64 {
    (a + P - b) % P
}
fn pow(mut a: u64, mut e: u64) -> u64 {
    let mut z = 1;
    while e > 0 {
        if e & 1 == 1 {
            z = m(z, a)
        }
        a = m(a, a);
        e >>= 1;
    }
    z
}
fn det(mut a: [[u64; 15]; 15]) -> u64 {
    let mut d = 1;
    for j in 0..15 {
        let Some(i) = (j..15).find(|&i| a[i][j] != 0) else {
            return 0;
        };
        if i != j {
            a.swap(i, j);
            d = sub(0, d);
        }
        let p = a[j][j];
        d = m(d, p);
        let u = pow(p, P - 2);
        for i in j + 1..15 {
            let c = m(a[i][j], u);
            for k in j..15 {
                a[i][k] = sub(a[i][k], m(c, a[j][k]));
            }
        }
    }
    d
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert!(
        args.len() == 2 || args.len() == 4,
        "full_minor_check D7_DIR [JOINT_AUDIT SHA256]"
    );
    let base = Path::new(&args[1]);
    let frozen_sha = "b12ca6fd9e9388b34c9739e3febca50355346f7ce8d9ba113457d269d2d0dcf6";
    let f = pin(
        &base.join("retained-parallel-evaluation/ledger/frozen-13.json"),
        frozen_sha,
    );
    let ob = pin(
        &base.join("prefix-proof-tools/observation-families.json"),
        "850e30aee3c4fae51a9bec4cb1c585691129d5b24e18ec7bf896208bb4229d6c",
    );
    let old = pin(
        &base.join("column15-reduction/c14-retained-adjustment.json"),
        "b579d22d0c988e40924a7f85bf20e5a5305606790186086a4f3f8889a50e3eb5",
    );
    let prev = pin(
        &base.join("../p05_117_c35_five_row_prefix_20261209/site1401/verified.json"),
        "d8b2ca096dd803f1c8b446a939643885db737838c0675761761c56a9faedb42f",
    );
    assert_eq!(old["rows_cancelled"], 13);
    assert_eq!(
        old["prefix_coefficients"],
        f["additive_c14_original_weights"]
    );
    assert_eq!(prev["site"], json!([1, 120, 30, 32703]));
    let hs = n(&prev["signed_normalized_response"]);
    assert_eq!(hs, 841);
    let mut a = [0; 13];
    let mut b = [0; 13];
    let mut leading = 1;
    let mut d = [0; 13];
    let mut basis = [[0; 13]; 13];
    let checks = f["checks_index_raw_lower_diagonal_beta_residual"]
        .as_array()
        .unwrap();
    assert_eq!(checks.len(), 13);
    for (i, v) in checks.iter().enumerate() {
        let x: Vec<_> = v.as_array().unwrap().iter().map(n).collect();
        assert_eq!(x.len(), 6);
        assert_eq!(x[0], i as u64);
        assert_eq!(x[5], 0);
        assert_eq!(x[1], (x[2] + m(x[3], x[4])) % P);
        assert_eq!(x[4], n(&f["monic_beta"][i]));
        assert_eq!(x[3], n(&ob["rows"][i]["diagonal"]));
        d[i] = x[3];
        assert_ne!(d[i], 0);
        leading = m(leading, d[i]);
        a[i] = n(&f["additive_c14_original_weights"][i]);
        for j in 0..13 {
            let w = n(&ob["monic_basis"][i][j]);
            basis[i][j] = w;
            if j >= i {
                assert_eq!(w, u64::from(j == i));
            }
            b[j] = (b[j] + m(w, x[4])) % P;
        }
    }
    assert_eq!(f["subtract_original_weights"], json!(b));
    assert_eq!(f["leading_minor"], leading);
    assert_eq!(leading, 61590);
    assert_eq!(prev["appended_minor"], m(leading, hs));
    let ht = 8632;
    let actual = if args.len() == 4 {
        let j = pin(Path::new(&args[2]), &args[3]);
        assert_eq!(j["kind"], "audited-normalized-Schur-functional");
        assert_eq!(j["prefix_sha"], frozen_sha);
        assert_eq!(j["formula"], "841*g(t)-h(t)*g(s)");
        assert_eq!(j["prime"], P);
        assert_eq!(j["s"], prev["site"]);
        assert_eq!(j["t"], json!([1, 180, 30, 49023]));
        assert_eq!(j["extra_scale"], 1);
        assert_eq!(j["h_t"], ht);
        assert_eq!(j["all_terms_verified"], true);
        assert_eq!(j["h_t_verified"], true);
        assert_eq!(j["witness_values_used"], false);
        Some(n(&j["signed_schur"]))
    } else {
        None
    };
    // Numeric direct elimination on synthetic completions, not archived physical A entries.
    // Choose old entries in monic basis, then convert each row back to original coordinates.
    for schur in [0, 1, P - 1, actual.unwrap_or(43021)] {
        for salt in [3, 41, 97] {
            let mut original = [[0; 15]; 15];
            for i in 0..15 {
                let mut r = [0; 13];
                for j in 0..13 {
                    let v = if i < j {
                        0
                    } else if i == j {
                        d[i]
                    } else {
                        (19 * i * j + 31 * i + 37 * j + salt) as u64 % P
                    };
                    r[j] = (0..j).fold(v, |acc, k| sub(acc, m(basis[j][k], r[k])));
                }
                original[i][..13].copy_from_slice(&r);
                let gs = salt as u64;
                let gt = m((schur + m(ht, gs)) % P, pow(hs, P - 2)); // only a synthetic split of the joint scalar
                let (h, g) = match i {
                    13 => (hs, gs),
                    14 => (ht, gt),
                    _ => (0, 0),
                };
                original[i][13] = (0..13).fold(h, |acc, k| sub(acc, m(a[k], r[k])));
                original[i][14] = (0..13).fold(g, |acc, k| (acc + m(b[k], r[k])) % P);
            }
            assert_eq!(det(original), m(leading, schur));
            original.swap(13, 14);
            assert_eq!(det(original), sub(0, m(leading, schur)));
        }
    }
    assert!((2..=255).all(|x| P % x != 0)); // floor(sqrt(P))=255
    let rt = 24297;
    let c = 41224;
    assert_eq!(m(rt, rt), P - 1);
    assert_eq!(m(c, c), P - 1);
    assert_eq!(rt + c, P);
    let illustrative_denoms = [
        2, 3, 4, 5, 6, 7, 8, 14, 16, 64, 84, 112, 192, 720, 8192, 16384, 1811939328, rt, c,
    ];
    for v in illustrative_denoms {
        let u = v % P;
        assert_eq!(m(u, pow(u, P - 2)), 1);
    }
    println!(
        "{}",
        json!({"leading_minor":leading,"historic_h_s":hs,"actual_admitted_schur":actual,"actual_selected_minor":actual.map(|x|m(leading,x)),"original_weight_gate":"13 monic projections and signed C14 ticket","synthetic_completions":12,"row_order":"retained 0..12, s, t","column_order":"old original 0..12, C14, C15","split_root":rt,"c":c,"audited_denominator_sample":illustrative_denoms,"full_integral_input_lineage_rederived":false,"physical_reads":0})
    );
}
