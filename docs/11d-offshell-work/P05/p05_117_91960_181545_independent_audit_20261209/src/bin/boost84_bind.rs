use serde_json::{json,Value};
use sha2::{Digest,Sha256};
use std::{env,fs,path::Path};
fn input(p: impl AsRef<Path>)->(Value,String){let b=fs::read(p).unwrap();(serde_json::from_slice(&b).unwrap(),format!("{:x}",Sha256::digest(b)))}
fn main(){
 let a:Vec<_>=env::args().collect(); let old=Path::new(&a[1]);let boost=Path::new(&a[2]);let audit=Path::new(&a[3]);
 let (mark,ms)=input(boost.join("marked-boost.json"));
 let expected:Vec<_>=(0..4).map(|i|{let mut v=vec![6;4];v[i]=2;json!([v,[2,3,4,6],-1])}).collect();
 assert_eq!(mark["boost_minus4_native_mark"],json!(expected));
 assert_eq!(mark["deck_even_direct_counts"],json!([0,2]));
 let mut binds=vec![];
 for g in [1,3,5,7]{
  let native=format!("native/j{g}-native.json");let (lhs,ls)=input(old.join(&native));let (rhs,rs)=input(boost.join(&native));let (ar,ars)=input(audit.join(format!("j{g}/receipt.json")));
  let (inv,is)=input(boost.join(format!("transport/j{g}/inverse.json")));
  assert!(inv["results"].as_array().unwrap().iter().any(|x|x["full_inverse_pass"]==true && x["production_transport_sha"]==ar["transport_sha"]));
  assert_eq!(lhs["basis_lift"],rhs["basis_lift"]);
  let mut l=lhs["maps"].as_array().unwrap().clone();let mut r=rhs["maps"].as_array().unwrap().clone();l.sort_by_key(|v|v["map_id"].as_str().unwrap().to_owned());r.sort_by_key(|v|v["map_id"].as_str().unwrap().to_owned());let ids=ar["columns"].as_array().unwrap();
  assert_eq!(l.len(),r.len());assert_eq!(r.len(),ids.len());
  let mut zero=vec![];
  for ((x,y),id) in l.iter().zip(r).zip(ids) {
   for k in ["map_id","highest_sha","epsilon"] {assert_eq!(x[k],y[k]);}
   assert_eq!(&y["map_id"],id);
   if y["terms"]==0 {let id=id.as_str().unwrap();assert!(id.contains("-s120-")||id.contains("-s210-"));zero.push(id);}
  }
  assert_eq!(zero.len(),[2,5,5,3][(g-1)/2]);
  binds.push(json!({"grade":g,"old_native_sha":ls,"boost_native_sha":rs,"inverse_sha":is,"numeric_sha":ars,"zero_labels":zero}));
 }
 println!("{}",json!({"schema":"p05-181545-next-boost-coefficient-identity-v1","mark_sha":ms,"grade_links":binds,"literal_deck_sign":1,"powers":[-4,-2]}));
}
