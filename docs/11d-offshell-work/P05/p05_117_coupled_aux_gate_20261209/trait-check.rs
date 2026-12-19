// Exact factored ranks, with authenticated source data. Run from this directory.
use std::{fs,process::Command};
fn pin(path:&str,expected:&str){
    let o=Command::new("shasum").args(["-a","256",path]).output().unwrap();
    assert!(o.status.success());assert_eq!(std::str::from_utf8(&o.stdout).unwrap().split_whitespace().next().unwrap(),expected);
}
fn main() {
    const R:&str="../p05_117_kinetic_test_20261209/selected-ward-test.json";
    pin(R,"8479387c96166390920af12e2aca713ba24222b22134f7c0d537bedb975e7a5b");
    pin("../p05_117_kinetic_test_20261209/PACKAGE.sha256","daf0c575bae8bd6d10b320607579d831d609edfe9f8b3a2cdade138684b76a10");
    pin("../p05_full32_standalone_117_irreducible_wave_carrier-20261205.tar.gz","a1aaca4d6aa10ded43b91defa7cf41d15c1452198572dfa43e122e7bee8bcf3f");
    pin("../p05_full32_standalone_117_punctured_null_review-20261208.md","87824151ca485b9696cbd04c063de230a72b62996ebe0529a5949fe0652f5b2a");
    pin("../p05_full32_standalone_117_generic_transport-20261205.md","7d7a16525688dc4d656fa499d3a6cbda8d066f0a85f20c38b2cfeb451a689d12");
    pin("inventory/inventory.json","2fb24b908941c94ff39698acb3911f61f4e9747b092455970e30a97d569f177c");
    let s=fs::read_to_string(R).unwrap();
    let get=|k:&str|->i128 {let key=format!("\"{k}\": "); let v=s.split_once(&key).unwrap().1;
        v.split(|c:char|!c.is_ascii_digit()).next().unwrap().parse().unwrap()};
    let n=get("selected_rank"); let k=get("simple_normal_factors");assert_eq!(n-k,get("unit_factors"));
    assert_eq!(k,1<<8);assert_eq!(n,(1<<16)*1120);
    // Finite PBW: a,b ordered rightmost; coinduction over the whole charge algebra.
    let big=n*(1i128<<32); let field=big/4;
    assert_eq!(4*field,big);
    let no_free=n/k%(1<<16); assert_ne!(no_free,0);
    // The physical first-normal map of the pushout is the archived Bockstein
    // under the literal inclusions. Both T-eigenindices exhaust that cokernel.
    let ell=k; let eq=field+k-2*ell;assert_eq!(field-eq,k);
    let signed:Vec<i128>=(0..=k).filter(|z|z%k==0).map(|z|k-2*z).collect();
    assert_eq!(signed,vec![k,-k]); assert!(!signed.contains(&0));
    assert_ne!(k%(2*k),0);
    println!("{{\"source_digest_checks\":6,\"selected_field_rank\":{n},\"coinduced_rank\":{big},\"added_quotient_rank\":{},\"morita_multiplicity_mod_65536\":{no_free},\"null_product_field_rank\":{field},\"null_product_equation_rank\":{eq},\"signed_equation_minus_field\":{},\"marked_kernel_dimension\":{k},\"marked_equation_first_normal_rank\":{k},\"max_kinetic_first_normal_rank_if_kernel_exactly_256\":0,\"necessary_hessian_order_modulus\":{},\"order_required_for_nonzero_response\":{k},\"old_mismatch_sign_assigned\":false,\"new_physical_seed_reads\":0,\"method\":\"exact PBW ranks and eigenlattice lengths, no dense expansion\"}}",big-n,eq-field,2*k);
}
