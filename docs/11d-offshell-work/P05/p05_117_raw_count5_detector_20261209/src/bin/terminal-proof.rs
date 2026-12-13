use serde_json::{json,Value};
use sha2::{Digest,Sha256};
use std::{fs,path::Path};
fn read(p:impl AsRef<Path>,h:&str)->Value{
 let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),h);
 serde_json::from_slice(&b).unwrap()
}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert_eq!(a.len(),3);let dir=Path::new(&a[1]);
 let r=read(dir.join("receipt.json"),&a[2]);let field=65521;
 assert_eq!(r["prime"],field);assert_eq!(r["target"],44);
 assert_eq!(r["seed_sha"],"8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796");
 assert_eq!(r["gravity_chart_sha"],"8a745a0eb8a2b88c2c40d1506a8e33c340af39cee598a356ab1ba765979993ad");
 assert_eq!(r["derivative_audit_sha"],"7fe41c587d483e49949be757dfaaceb413bdb1919d6cb998d39a4ae6bb8bb2b8");
 assert_eq!(r["matched_derivative_entries"],28);
 let get=|name:&str|r[name].as_str().unwrap();let p=read(dir.join("plan.json"),get("plan_sha"));
 assert_eq!(p["bank_sha"],r["bank_sha"]);assert_eq!(p["target"],44);assert_eq!(p["left_highest_mask"],0);
 assert_eq!(p["contractions_sha"],"4e1e4dda9f208781b979450eff1a2aaa428478130914d78d8e5234a6c9ea65fa");
 assert_eq!(p["formal_roots_sha"],"1ecc30c4466e9487a642f28d25dc81d01bbef7f8041b88ddb4aed77801aa57bc");
 assert_eq!(p["polynomial_equivariance_controls"],43);
 let b:Vec<[i64;5]>=serde_json::from_value(read(dir.join("bank.json"),get("bank_sha"))).unwrap();
 let t:Vec<[i64;7]>=serde_json::from_value(read(dir.join("terms.json"),get("terms_sha"))).unwrap();
 assert_eq!(b.len(),776);assert_eq!(b.len(),t.len());assert_eq!(p["combined_keys"],b.len());assert_eq!(r["keys"],b.len());
 let mut last=None;let mut sum=0;
 for ([r,t,u,w,lambda],a) in b.into_iter().zip(t){
  let key=[r,t,u,w];assert!(last.is_none_or(|x|x<key));last=Some(key);
  assert_eq!(a[..5],[r,t,u,w,lambda]);assert!((0..5).contains(&r));
  assert!(key[1..].iter().all(|i|(0..256).contains(i)));assert!((1..field).contains(&lambda));
  let (_,raw,term)=(a[4],a[5],a[6]);assert!((0..field).contains(&raw));assert_eq!(term,(lambda*raw)%field);sum=(sum+term)%field;
 }
 assert_eq!(sum,r["signed_count5"].as_i64().unwrap());let amp=p["amp"].as_i64().unwrap();
 let unit=(1..field).find(|&i|(i*amp)%field==1).unwrap();
 println!("{}",json!({"schema":"p05-91960-ordinary-terminal-proof-audit-v1","producer_sha":a[2],"bank_sha":r["bank_sha"],"terms_sha":r["terms_sha"],"plan_sha":r["plan_sha"],"signed":sum,"canonical_unit_amplitude_residue":sum*unit%field,"keys":776,"scope":"proof-only arithmetic and immutable parent bindings; raw leaves not re-evaluated","physical_reads":0}));
}
