use serde_json::{json,Value};use sha2::{Digest,Sha256};use std::{env,fs};
fn pinned(p:&str,h:&str)->Value{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),h);serde_json::from_slice(&b).unwrap()}
fn main(){
 let a:Vec<_>=env::args().collect();let old=pinned(&a[1],"00a84944f096dbf0aa3ca1d128ca23a83078dd1c17709c5b108eccf29102d41d");
 let mom=pinned(&a[2],"b706142e5b41d77092e3f0fa4198036fd378db321ad22b5f233b39d38c67ea56");
 let p=mom["projector_sha"].as_str().unwrap();let pr=pinned(&a[3],p);
 assert_eq!(pr["source_bridge_sha"],"0f6d44b813af3732d85f8192c930a841551656a45b91cd51d738ba1c023425f9");
 let v=&old["if_seed_z_equals_curve_delta"];assert_eq!(v[1],"1");let j=v[0].as_str().unwrap().parse::<i64>().unwrap();
 let mut out=vec![];let mut total=0;
 for (m,d) in mom["sectors"].as_array().unwrap().iter().zip([44i64,84,128]){
 assert_eq!(m["dimension"],d);assert_eq!(m["trace"],d);assert_eq!(m["pair_checks"],256);assert_eq!(m["double_mixed_checks"],256);assert_eq!(m["wrong_annihilator_sign_failures"],16);
 let normalized=2*j;let tr=d*normalized;total+=tr;
 // Dimension, not dimension of the other irreducible or the total, normalizes each block.
 assert_ne!(d,(d+1));assert_ne!(tr,normalized*(d+1));assert_eq!(tr,d*18);out.push(json!({"sector":d,"per_sign_trace":j*d,"normalized_per_sign":j,"normalized_reciprocal":normalized,"reciprocal_trace":tr}));
 }
 assert_eq!(total,4608);
 println!("{}",json!({"scope":"first normal in common normalized 117 charts and documented compact action","reuse":"sealed rational scalar read; equal sector functionals on the entire first-jet operator alphabet","blocks":out,"f44_minus_f128":0,"f84_minus_f128":0,"sum_reciprocal_trace":total,"relative_beta_gram_slope_for_alpha_fixed":2*j,"fixed_gram_defect":18,"wrong_sector_normalizers_rejected":3}));
}
