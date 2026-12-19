use std::fs;use serde_json::{Value as V,json};use num_rational::BigRational as Q;use num_traits::Zero;use sha2::{Sha256,Digest};
fn main(){let a:Vec<_>=std::env::args().collect();let bytes=fs::read(&a[1]).unwrap();let mut z:V=serde_json::from_slice(&bytes).unwrap();assert_eq!(z["complete"],true);let mask=[4,4,4,4,4,5];let mut counts=[0;6];let mut partial=Q::zero();
 for r in z["rows"].as_array_mut().unwrap(){let k=r["key"].as_array().unwrap().iter().map(|x|x.as_u64().unwrap() as usize).collect::<Vec<_>>();if k[0]==1&&k[2]==mask[k[1]]{counts[k[1]]+=1;*r=json!({"key":k,"complete":false,"blinded_for_archived_cross_order":true});}
 else if k[0]==1{partial+=r["trace"].as_str().unwrap().parse::<Q>().unwrap();}}
 assert!(counts.iter().all(|&x|x>0));z["b6"]=V::Null;z["complete"]=V::Bool(false);z["obstructed"][1]=counts.iter().sum::<usize>().into();z["trace_by_n_partial_if_obstructed"][1]=partial.to_string().into();z["scope"]="nonproduction blind omission of six complete n1 right-length groups for independent archived b5 bridge".into();
 z["direct_join_sha"]=format!("{:x}",Sha256::digest(&bytes)).into();z["blinded_counts_per_k"]=json!(counts);
 println!("{}",z);
}
