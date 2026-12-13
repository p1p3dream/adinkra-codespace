use serde_json::{json,Value};
use sha2::{Digest,Sha256};
use std::{collections::{BTreeSet as S,BTreeMap as M},fs,process::Command};
const RAW:&str="87a981f2f6d2d5afefff87d328d2fa48b44e8d1435c11bcfc65feb30ac07eaf4";
const T:&str="a1aaca4d6aa10ded43b91defa7cf41d15c1452198572dfa43e122e7bee8bcf3f";
type W=[i64;5];
type V=[i64;4];
fn hash(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn pin(p:&str,h:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(hash(&b),h);b}
fn gcd(mut x:i128,mut y:i128)->i128{while y!=0{(x,y)=(y,x%y);}x.abs()}
fn dim(w:&[i64],b4:bool)->i128{
 let n=w.len();let rho:Vec<_>=(0..n).map(|i|2*(n-1-i)as i64+i64::from(b4)).collect();
 let x:Vec<_>=w.iter().zip(&rho).map(|(a,b)|a+b).collect();let(mut p,mut q)=(1i128,1i128);
 let mut mul=|a:i64,b:i64|{
  let(mut a,mut b)=(a as i128,b as i128);let g=gcd(a,b);a/=g;b/=g;let g=gcd(a,q);a/=g;q/=g;let g=gcd(b,p);b/=g;p/=g;p*=a;q*=b;
 };
 for i in 0..n{
  if b4{mul(x[i],rho[i]);}
  for j in i+1..n{mul(x[i]*x[i]-x[j]*x[j],rho[i]*rho[i]-rho[j]*rho[j]);}
 }
 assert_eq!(q,1);p
}
fn branch(w:W)->S<V>{
 let a=[w[1],w[2],w[3],w[4].abs()];
 let mut v=S::new();
 for i in (a[0]..=w[0]).step_by(2){for j in (a[1]..=w[1]).step_by(2){
  for k in (a[2]..=w[2]).step_by(2){for l in(a[3]..=w[3]).step_by(2){v.insert([i,j,k,l]);}}
 }}
 v
}
fn c4(w:W)->i64{w.iter().enumerate().map(|(i,x)|x*(x+4*(4-i as i64))).sum()}
fn dual(mut w:W)->W{w[4]=-w[4];w}
fn degrees(v:&S<V>)->Vec<Value>{v.iter().map(|w|json!([w,dim(w,true)as u64])).collect()}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert_eq!(a.len(),3);
 let r:Value=serde_json::from_slice(&pin(&a[1],RAW)).unwrap();
 pin(&a[2],T);
 let q=Command::new("tar").args(["-xOzf",&a[2],"representation/characters.json"]).output().unwrap();assert!(q.status.success());
 let ch:Value=serde_json::from_slice(&q.stdout).unwrap();let ch_sha=hash(&q.stdout);
 assert_eq!(ch["raw_character"],RAW);
 let q2=Command::new("tar").args(["-xOzf",&a[2],"representation/audit.md"]).output().unwrap();assert!(q2.status.success());
 let audit=std::str::from_utf8(&q2.stdout).unwrap();
 assert!(audit.contains("dim M_+=dim M_-=25"));assert!(audit.contains("73,400,320"));
 let sel=[3,3,1,1,1];let comps=branch(sel);assert_eq!(comps,branch(dual(sel)));assert_eq!(dim(&sel,false),560);
 assert_eq!(json!(degrees(&comps)),json!([[[3,1,1,1],128],[[3,3,1,1],432]]));
 let old=[3,1,1,1,1];let bc=branch(old);assert_eq!(json!(degrees(&bc)),json!([[[1,1,1,1],16],[[3,1,1,1],128]]));
 let mut packets=vec![];let mut matches=vec![];let mut labels=S::new();
 for t in r["parity_packets"].as_array().unwrap(){
  let p=t["fock_parity"].as_u64().unwrap();
  let mut mm=M::new();let mut compact_labels=0;let(mut cm,mut sym,mut un,mut alt)=(0,0,0,0);
  let mut compact_candidates=vec![];
  for v in t["isotypes"].as_array().unwrap(){
   let w:W=serde_json::from_value(v["doubled_highest"].clone()).unwrap();assert_eq!((w[0]%2)as u64,1-p);
   let m=v["multiplicity_upper"].as_u64().unwrap();assert!(mm.insert(w,m).is_none());assert!(labels.insert(w));
   assert_eq!(dim(&w,false) as u64,v["dim"].as_u64().unwrap());assert_eq!(c4(w),v["four_times_casimir"].as_i64().unwrap());
   let d=branch(w);assert_eq!(d.iter().map(|w|dim(w,true)).sum::<i128>(),dim(&w,false));
   if c4(w)==117{assert_eq!(p,0);assert!(w==sel||w==dual(sel));assert_eq!(m,25);matches.push(w);}
   let inter=d.intersection(&comps).cloned().collect::<S<_>>();
   if !inter.is_empty(){compact_labels+=1;cm+=inter.len()as u64*m;compact_candidates.push(json!([w,m,degrees(&inter)]));}
   un+=m*m;sym+=m*(m+1)/2;alt+=m*(m-1)/2;
  }
  for (&w,&m)in &mm{assert_eq!(mm[&dual(w)],m);}
  let size:u64=mm.iter().map(|(w,&m)|dim(w,false)as u64*m).sum();
  assert_eq!(size,36_700_160);assert_eq!(mm.len(),if p==0{92}else{102});
  packets.push(json!({"raw_Fock_packet_parity":p,"geometric_labels":mm.len(),"geometric_cover_dimension":size,"ambient_unrestricted_form_count_upper":un,"ambient_twisted_symmetric_form_count_upper":sym,"ambient_twisted_alternating_count_upper":alt,"compact_128_or_432_overlap_labels":compact_labels,"compact_overlap_Hom_upper_from_one_selected_sheet":cm,"compact_candidates":compact_candidates,"scope":"upper envelope of raw covering packets; not exact post-gauge pairing counts"}));
 }
 assert_eq!(labels.len(),194);assert_eq!(matches.len(),2);
 let mut actual=vec![];
 for p in ch["geometric"].as_array().unwrap(){
  for b in p["bins"].as_array().unwrap(){if b["c2"]!=117{continue}
    assert_eq!(p["parity"],0);assert!(b["ineligible"].as_array().unwrap().is_empty());
    for j in b["eligible"].as_array().unwrap(){assert_eq!(j["multiplicity_upper"],25);actual.push(j["doubled_highest"].clone());}
  }
 }
 assert_eq!(actual.len(),2);
 println!("{}",json!({"schema":"p05-117-selected-auxiliary-Hom-inventory-v1","raw_character_sha":RAW,"standalone_tar_sha":T,"standalone_character_sha":ch_sha,"standalone_independent_audit_sha":hash(&q2.stdout),"branch_560":degrees(&comps),"branch_144":degrees(&bc),"new_exact_mixed_compact_control":{"compact_Hom_144_to_560":bc.intersection(&comps).count(),"D5_Hom_144_to_560":0,"shared_dimension":128},"raw_packets":packets,"selected_and_actual_bin":{"actual_split_weights":actual,"selected_split_multiplicities":[1,1],"actual_bin_split_multiplicities":[25,25],"selected_generic_even_joint_Hom":2,"selected_generic_odd_joint_Hom":0,"selected_even_reciprocal_forms":2,"selected_to_actual_bin_even_joint_Hom":50,"selected_to_actual_bin_quotient_even_joint_Hom":48,"actual_bin_even_unrestricted_forms":1250,"actual_bin_even_symmetric_reciprocal_forms":650,"actual_bin_auxiliary_alternating_multiplicity_dimension":600},"physical_reads":0}));
}
