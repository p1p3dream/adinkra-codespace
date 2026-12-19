use std::{fs,collections::BTreeSet};use serde_json::{Value as V,json};use sha2::{Digest,Sha256};
fn h(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn u(x:&V)->u64{x.as_u64().unwrap()}
fn f(x:i64,p:i64)->i64{x.rem_euclid(p)}
fn dec(s:&str,p:i64)->i64{let x=s.trim_start_matches('-').bytes().fold(0,|a,b|f(10*a+i64::from(b-b'0'),p));if s.starts_with('-'){f(-x,p)}else{x}}
fn inv(mut a:i64,p:i64)->i64{assert_ne!(a,0);let(mut pow,mut x)=(p-2,1);while pow>0{if pow%2==1{x=f(x*a,p);}a=f(a*a,p);pow/=2;}x}
fn val(s:&str,p:i64)->i64{if let Some((n,d))=s.split_once('/'){f(dec(n,p)*inv(dec(d,p),p),p)}else{dec(s,p)}}
fn s(v:&V)->&str{v.as_str().unwrap()}
fn main(){
 let a:Vec<_>=std::env::args().collect();let r=fs::read(&a[1]).unwrap();let z:V=serde_json::from_slice(&r).unwrap();let root=&a[2];let pri=fs::read(format!("{root}/prior-node124.json")).unwrap();
 let ps=[65521,65537];let mut totals=[[0i64;4];2];let mut count=0;let mut done=[0usize;4];let mut mutant=[false;2];
 let mut keys=BTreeSet::new();
 for y in z["rows"].as_array().unwrap(){
  let key:[u64;7]=y["key"].as_array().unwrap().iter().map(u).collect::<Vec<_>>().try_into().unwrap();
  assert!(keys.insert(key));let [n,k,t,b,r,i,j]=key;let n=n as usize;
  if y["complete"]!=true{continue;}done[n]+=1;
  if y.get("torus_overcharge_zero")==Some(&V::Bool(true)){assert_eq!(y["trace"],"0");continue;}
  let mut part=[0i64;2];
  for a in y["physical_terms"].as_array().unwrap(){let id=u(&a[0]);let p=format!("{root}/nodes/{id}/{b}/n{n}-k{k}-h{t}-r{r}-i{i}-j{j}.json");
   let is_prior=id==124&&key==[0,2,6,0,2,2,0];let b=if is_prior{pri.clone()}else{fs::read(p).unwrap()};
   assert_eq!(h(&b),s(&a[2]));let v:V=serde_json::from_slice(&b).unwrap();assert_eq!(v["node"],id);
   if !is_prior{assert_eq!(v["normal_slot"],json!(key));}
   for (q,p) in ps.into_iter().enumerate(){let w=val(s(&a[1]),p);let t=f(w*dec(s(&v["num"]),p)*inv(dec(s(&v["den"]),p),p),p);part[q]=f(part[q]+t,p);
    if t!=0{assert_ne!(f(part[q]-t,p),part[q]);assert_ne!(f(part[q]-2*t,p),part[q]);mutant[q]=true;}}
   count+=1;
  }
  for (q,p) in ps.into_iter().enumerate(){assert_eq!(part[q],val(s(&y["trace"]),p));totals[q][n]=f(totals[q][n]+part[q],p);}
 }
 for (q,p) in ps.into_iter().enumerate(){for n in 0..4{assert_eq!(totals[q][n],val(s(&z["trace_by_n_partial_if_obstructed"][n]),p));}assert!(mutant[q]);
 if z["complete"]==true{let b6=f(totals[q].iter().sum::<i64>()*inv(7,p),p);assert_eq!(b6,val(s(&z["b6"]),p));}}
 println!("{}",json!({"audit_complete":true,"paired_full_receipt":z["complete"],"join_sha":h(&r),"distinct_leaf_keys":keys.len(),"families_checked":done,"signed_input_receipts_rehashed":count,"two_prime_results":ps.into_iter().zip(totals).map(|(p,v)|json!({"p":p,"normal_subtotals_mod_p":v})).collect::<Vec<_>>(),"signed_omission_controls":mutant,"physical_replay":false}));
}
