use num_bigint::BigInt as Z;use num_rational::BigRational as R;
use serde_json::{json,Value};use sha2::{Digest,Sha256};use std::{fs,collections::BTreeSet};
fn r(n:i64,d:i64)->R{R::new(n.into(),d.into())}
fn h(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn main(){
 let a:Vec<_>=std::env::args().collect();let b=fs::read(&a[1]).unwrap();
 assert_eq!(h(&b),"30640c8bc5dedbb508dfd3881df4c9b961141afb27e876963a0f262664ad3a74");
 let o=fs::read(&a[2]).unwrap();let oh=h(&o);let mut old:[R;7]=std::array::from_fn(|_|r(0,1));
 let mut seen=BTreeSet::new();
 for l in String::from_utf8(o).unwrap().lines().filter(|x|x.starts_with("k=")){
  let(k,l)=l.split_once(" hits ").unwrap();let k=k[2..].parse::<usize>().unwrap();
  let(_,v)=l.split_once(" trace ").unwrap();let(n,d)=v.split_once('/').unwrap();
  assert!(seen.insert(k));old[k]=R::new(n.parse().unwrap(),d.parse().unwrap())*r(84,1);
 }
 assert_eq!(seen,(0..5).collect());assert_eq!(old.iter().cloned().sum::<R>(),r(0,1));
 let mut n1:[R;7]=std::array::from_fn(|_|r(0,1));
 let mut old5:[R;7]=std::array::from_fn(|_|r(0,1));
 let mut bins:[R;3]=std::array::from_fn(|_|r(0,1));
 let mut seen=BTreeSet::new();let mut tuples=BTreeSet::new();
 for l in String::from_utf8(b).unwrap().lines(){
  let j:Value=serde_json::from_str(l).unwrap();let ax=j["axis"].as_u64().unwrap()as usize;
  assert!(seen.insert(ax));let q= [1,-2,2,-2,2,-2,2,-2,2][ax];
  assert_eq!(j["q"].as_i64().unwrap(),q);
  let w=r(-2,9*q);let d:Z=j["denominator"].as_str().unwrap().parse().unwrap();
  for u in j["terms"].as_array().unwrap(){
   let k=u[0].as_u64().unwrap()as usize;let ld=u[1].as_u64().unwrap()as usize;
   let rd=u[2].as_u64().unwrap()as usize;let ru=u[3].as_u64().unwrap()as usize;let h=rd+ru;
   assert!(k<=5&&h<=2&&ld<=8&&ld+rd<=5+k&&8-ld+ru<=5-k);
   assert!(tuples.insert((ax,k,ld,rd,ru)));
   let v=R::new(u[4].as_str().unwrap().parse().unwrap(),d.clone())*&w;
   old5[k]+=&v;bins[h]+=&v;n1[k]+=v*(r(12,1)+r(2*h as i64,3));
  }
 }
 assert_eq!(seen.len(),9);assert_eq!(tuples.len(),450);assert_eq!(old5.iter().cloned().sum::<R>(),r(0,1));
 let t=n1.iter().cloned().sum::<R>();assert_eq!(t,&bins[1]*r(2,3)+&bins[2]*r(4,3));
 println!("{}",json!({"schema":"m6-omega-cached-orders-independent-v1","quartic_log_sha":oh,"cases":tuples.len(),"n1_trace":t.to_string(),"n1_by_k":n1.map(|x|x.to_string()),"by_right_length_prior_fifth":bins.map(|x|x.to_string()),"n2_trace":"0","n2_by_k":old.map(|x|x.to_string()),"cached_omega_coefficient":(t*r(2,231)).to_string()}));
}
