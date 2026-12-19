use std::fs;use serde_json::{Value as V,json};use sha2::{Sha256,Digest};use num_rational::BigRational as Q;
fn pin(p:&str)->(V,String){let b=fs::read(p).unwrap();(serde_json::from_slice(&b).unwrap(),format!("{:x}",Sha256::digest(&b)))}
fn f(x:&V)->Q{x.as_str().unwrap().parse().unwrap()}
fn main(){
 let a:Vec<_>=std::env::args().collect();let(t,sh)=pin(&a[1]);let(x,xh)=pin(&a[2]);let(b,bh)=pin(&a[3]);
 assert_eq!(x["audit_complete"],true);assert_eq!(x["join_sha"],sh);assert_eq!(b["factored_snapshot_sha"],sh);assert_eq!(b["complete_n1"],true);
 assert_eq!(b["literal_b3_and_b4_control"],json!(["1","9"]));assert_eq!(b["b5_source_sha"],"fd109de1ceeb520e87e45dfc718b3e7101ff8a0d7e2f741efb7e196c23145371");
 for i in [0,2,3]{assert_eq!(t["obstructed"][i],0);}
 let tr=t["trace_by_n_partial_if_obstructed"].as_array().unwrap();
 let normal=[f(&tr[0]),f(&b["n1_trace"]),f(&tr[2]),f(&tr[3])];
 let v:Q=normal.iter().cloned().sum();let ans=&v/7.to_string().parse::<Q>().unwrap();
 if t["complete"]==true{assert_eq!(t["b6"].as_str().unwrap(),ans.to_string());}
 println!("{}",json!({"complete":true,"b6":ans.to_string(),"trace_k":v.to_string(),"normal_traces":normal.map(|v|v.to_string()),"typed_residue_sha":sh,"typed_audit_sha":xh,"old_b5_bridge_sha":bh,"source":"n0,n2,n3 exact direct spectral; n1 complete by independent signed old-b5 native-order transfer, with exact old b3/b4 controls","physical_replay":false}));
}
