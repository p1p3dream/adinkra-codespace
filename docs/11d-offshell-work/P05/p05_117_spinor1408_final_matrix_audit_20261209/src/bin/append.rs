mod prior {
    #![allow(dead_code)]
    include!("../main.rs");
    fn read_pin(path: &str, pin: &str) -> (Value, String) {
        let (a, b) = read(Path::new(path));
        assert_eq!(b, pin, "raw input identity: {path}");
        (a, b)
    }
    pub fn append() {
        let arg: Vec<_> = env::args().collect();
        assert_eq!(
            arg.len(),
            5,
            "append PRIOR_AUDIT PUBLISHED_38 ORIGINAL_TWO SHA_OF_ORIGINAL_TWO"
        );
        let (old, old_sha) = read_pin(
            &arg[1],
            "c38d6ffdc74c5f2e1199d52e545fd644b12c37aacc76a8c666759582564e6fb1",
        );
        let (pub38, pub_sha) = read_pin(
            &arg[2],
            "e82a167714d97bd0aae1278d549f26fc5f204893aeb9575c62cf4b467e72f34b",
        );
        let (raw, raw_sha) = read_pin(&arg[3], &arg[4]);
        assert_eq!(old["prime"], P);
        assert_eq!(raw["prime"], P);
        assert_eq!(old["columns"], pub38["columns"]);
        assert_eq!(old["columns"], raw["columns"]);
        assert_eq!(old["rows"], pub38["common_sites"]);
        assert_eq!(raw["rows"], json!([[1, 82, 30], [1, 140, 114]]));
        let raw_a: Vec<Vec<i64>> = serde_json::from_value(raw["matrix"].clone()).unwrap();
        let old_a: Vec<Vec<i64>> = serde_json::from_value(old["matrix"].clone()).unwrap();
        let rr: Vec<usize> = serde_json::from_value(pub38["selected_rows"].clone()).unwrap();
        let cc: Vec<usize> = serde_json::from_value(pub38["selected_columns"].clone()).unwrap();
        let ker: Vec<Vec<i64>> = serde_json::from_value(old["canonical_kernel"].clone()).unwrap();
        assert_eq!(cc, (0..38).collect::<Vec<_>>());
        assert_eq!(rr.len(), 38);
        assert_eq!(rr.iter().collect::<S<_>>().len(), 38);
        assert_eq!(old["canonical_kernel_free_column_indices"], json!([38, 39]));
        assert_eq!(old_a.len(), 42);
        assert_eq!(raw_a.len(), 2);
        assert_eq!(ker.len(), 2);
        assert!(
            old_a
                .iter()
                .chain(&raw_a)
                .chain(&ker)
                .all(|r| r.len() == 40 && r.iter().all(|x| (0..P).contains(x)))
        );
        let m38: Vec<Vec<i64>> = rr
            .iter()
            .map(|&i| cc.iter().map(|&j| old_a[i][j]).collect())
            .collect();
        assert_eq!(pub38["minor"], json!(m38));
        let (d38, _) = bareiss(&m38);
        let r38 = md((&d38 % P).to_string().parse().unwrap());
        assert_eq!(r38, 31442);
        let dots = |m: &[Vec<i64>]| -> Vec<Vec<i64>> {
            m.iter()
                .map(|r| {
                    ker.iter()
                        .map(|k| md(r.iter().zip(k).map(|(&a, &b)| a * b).sum()))
                        .collect()
                })
                .collect()
        };
        assert!(dots(&old_a).iter().flatten().all(|&x| x == 0));
        let schur = dots(&raw_a);
        let delta = md(schur[0][0] * schur[1][1] - schur[1][0] * schur[0][1]);
        let literal: Vec<Vec<i64>> = rr
            .iter()
            .map(|&i| old_a[i].clone())
            .chain(raw_a.iter().cloned())
            .collect();
        let (ri, ci, direct_mod) = rank(&literal);
        if delta != 0 {
            assert_eq!(ri.len(), 40);
            assert_eq!(ci.len(), 40);
        }
        assert_eq!(
            direct_mod,
            md(r38 * delta),
            "Schur/direct modular disagreement"
        );
        let (integer, ndiv) = bareiss(&literal);
        let residue = md((&integer % P).to_string().parse().unwrap());
        assert_eq!(residue, direct_mod);
        println!(
            "{}",
            json!({"schema":"p05-1408-literal-append-bareiss-v1","prime":P,"old_arithmetic_sha":old_sha,"published_minor_sha":pub_sha,"new_original_rows_sha":raw_sha,"new_rows":raw["rows"],"columns":old["columns"],"old_selected_rows":rr,"original_new_matrix":raw_a,"literal_matrix":literal,"literal_matrix_sha_compact_json":h(serde_json::to_string(&literal).unwrap().as_bytes()),"old_minor_residue":r38,"new_canonical_kernel_dots":schur,"schur_mod_determinant":delta,"literal_rank":ri.len(),"exact_divisions":ndiv,"integer_residue_representative_determinant":integer.to_string(),"determinant_mod_65521":residue,"scope":"Bareiss on literal residue representatives, not the physical rational determinant"})
        );
    }
}
fn main() {
    prior::append();
}
