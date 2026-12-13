use std::{fs,path::Path,collections::{BTreeMap,BTreeSet}};
use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use num_traits::Zero;
use serde_json::{Value,json};
use sha2::{Sha256,Digest};
fn rec(path:impl AsRef<Path>)->(Value,String){
 let b=fs::read(path).unwrap();(serde_json::from_slice(&b).unwrap(),format!("{:x}",Sha256::digest(&b)))
}
fn v(x:&Value)->usize{x.as_u64().unwrap()as usize}
fn f(x:&Value)->Q{x.as_str().unwrap().parse().unwrap()}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert_eq!(a.len(),2);let p=Path::new(&a[1]);
 let (j,jh)=rec(p.join("final-k6-spectral.json"));assert_eq!(jh,"2a129aadcbe59f50d73f2866763df6c571a61f79aa24fee474865f56829f860f");
 let (audit,ah)=rec(p.join("final-k6-spectral-audit.json"));assert_eq!(ah,"93d7306e171a481e5985ea6ebe20c73c0880075795e666c9f673b77faf341ceb");assert_eq!(audit["join_sha"],jh);
 let (bridge,bh)=rec(p.join("blind-k6-bridge-final.json"));assert_eq!(bh,"ff70d20fc8bd7646f92d049bbbe1f8a5d6789ad7026263bc4666dc4a6f116af4");
 let mut sums=[();4].map(|_|Q::zero());
 let mut used=BTreeSet::new();let mut nodes=BTreeSet::new();let mut families=[0;4];let mut file_chain=Sha256::new();
 for row in j["rows"].as_array().unwrap(){
  assert_eq!(row["complete"],true);
  let key=row["key"].as_array().unwrap().iter().map(v).collect::<Vec<_>>();
  let [n,k,h,rt,r,i,l]:[usize;7]=key.try_into().unwrap();families[n]+=1;
  let mut sum=Q::zero();
  if let Some(physical)=row["physical_terms"].as_array(){
   let weights=row["spectral_weights"].as_array().unwrap().iter().map(|w|(v(&w[0]),f(&w[1]))).collect::<BTreeMap<_,_>>();
   for t in physical{
    let id=v(&t[0]);let w=f(&t[1]);assert_eq!(w,weights[&id]);assert!(!w.is_zero());
    let path=if id==124&&[n,k,h,rt,r,i,l]==[0,2,6,0,2,2,0]{"prior-node124.json".to_string()}else{format!("nodes/{id}/{rt}/n{n}-k{k}-h{h}-r{r}-i{i}-j{l}.json")};
    let (x,h)=rec(&path);assert_eq!(h,t[2]);
    assert_eq!(x["node"],id);
    let val=Q::new(x["num"].as_str().unwrap().parse::<Z>().unwrap(),x["den"].as_str().unwrap().parse::<Z>().unwrap());
    sum+=val*w;assert!(used.insert(h.clone()));nodes.insert(id);
    file_chain.update(format!("{path}\t{h}\n"));
   }
  }else{assert_eq!(row["torus_overcharge_zero"],true);}
  assert_eq!(sum,f(&row["trace"]));sums[n]+=sum;
 }
 assert_eq!(families,[714,588,462,166]);assert_eq!(used.len(),36313);
 for n in 0..4{
  assert_eq!(sums[n],f(&j["trace_by_n_partial_if_obstructed"][n]));
  assert_eq!(sums[n],f(&bridge["normal_traces"][n]));
 }
 for n in [2,3]{let (x,_)=rec(format!("normal{n}-component.json"));assert_eq!(sums[n],f(&x["trace_k"]));}
 let total:Q=sums.iter().sum();let b6=&total/Q::from_integer(Z::from(7));assert_eq!(b6,f(&j["b6"]));assert_eq!(b6,f(&bridge["b6"]));assert_eq!(total,Q::from_integer(220.into()));
 println!("{}",json!({"complete":true,"method":"Owner exact rational re-sum of every spectral physical leaf SHA, compared against typed rows, baseline n2/n3, and blind old-b5 bridge; not full generic-grid join","b6":b6.to_string(),"trace_k":total.to_string(),"normal_subtotals":sums.map(|q|q.to_string()),"nodes":nodes.len(),"families":families,"physical_leaf_count":used.len(),"receipt_hashes":{"spectral":jh,"spectral_independent":ah,"blind_bridge":bh,"physical_chain":format!("{:x}",file_chain.finalize())}}));
}
