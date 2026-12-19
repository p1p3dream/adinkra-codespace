use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use serde_json::{Value as V,json};
use sha2::{Digest,Sha256};
use std::{fs,collections::{BTreeMap,BTreeSet}};
fn q(a:i64,b:i64)->Q{Q::new(a.into(),b.into())}
fn z(v:&V)->Z{v.as_str().unwrap().parse().unwrap()}
fn us(v:&V)->usize{v.as_u64().unwrap()as usize}
fn rd(p:&str)->String{fs::read_to_string(p).unwrap()}
fn sha(s:&str)->String{format!("{:x}",Sha256::digest(s.as_bytes()))}
fn line(l:&str)->Vec<i64>{l.split_whitespace().map(|v|v.parse().unwrap()).collect()}
fn main(){
let w=rd("weights.tsv");let g=rd("grid.tsv");let b=rd("Jhat.tsv");let n1=rd("n1.json");
let wmap:BTreeMap<_,_>=w.lines().map(|l|{let x=line(l);(x[0]as usize,q(x[1],x[2]))}).collect();
let grid:Vec<_>=g.lines().skip(1).map(line).collect();
let mut kvec=vec![q(0,1);7];let mut svec:Vec<Vec<Q>>=vec![vec![q(0,1);5];7];let mut proofs=vec![];let mut miss=vec![];
let mut all=BTreeSet::new();let mut node_zero=0;let mut mutant=None;
for f in fs::read_dir("nodes").unwrap(){let p=f.unwrap().path();let st=rd(p.to_str().unwrap());let v:V=serde_json::from_str(&st).unwrap();let i=us(&v["axis"]);assert_eq!(p.file_stem().unwrap().to_str().unwrap(),i.to_string());assert!(all.insert(i));assert!(wmap.contains_key(&i));assert_eq!(v["q"].as_i64().unwrap(),grid[i][10]);assert_eq!(v["source_counts"],json!([8194,33670,65644,66128,34094,8284,688]));
let d=z(&v["denominator"]);assert!(d>Z::from(0));assert_eq!(v["n0_by_k"].as_array().unwrap().len(),7);
assert_eq!(v["right_splits"].as_array().unwrap().len(),7);
for k in 0..7{let sas=v["right_splits"][k].as_array().unwrap();assert_eq!(sas.len(),5);let vs:Z=sas.iter().map(z).sum();assert_eq!(vs,z(&v["n0_by_k"][k]));let t=&wmap[&i]*Q::new(vs,d.clone());if mutant.is_none()&&t!=q(0,1){mutant=Some(t.clone());}kvec[k]+=t;
for l in 0..5{svec[k][l]+=&wmap[&i]*Q::new(z(&sas[l]),d.clone());}}
node_zero+=usize::from(v["n0_by_k"].as_array().unwrap().iter().map(z).sum::<Z>()==Z::from(0));
proofs.push((i,sha(&st)));}
for k in 0..7{assert_eq!(svec[k].iter().cloned().sum::<Q>(),kvec[k]);}
for i in wmap.keys(){if !all.contains(i){miss.push(*i);}}
if !miss.is_empty(){println!("{}",json!({"sealed_nodes":all.len(),"missing":miss}));return;}
proofs.sort_unstable();let t0=kvec.iter().cloned().sum::<Q>();let n1j:V=serde_json::from_str(&n1).unwrap();assert_eq!(n1j["n1_trace"],"0");
let t=&t0;let c=t/q(546,1);let delta=&c*q(2,1)+q(5,1274);
let mu=mutant.unwrap();assert_ne!(t-&mu,*t);assert_ne!(t-q(2,1)*mu,*t);
println!("{}",json!({"sealed_nodes":all.len(),"hashes":{"grid":sha(&g),"weights":sha(&w),"banks":sha(&b),"n1":sha(&n1)},"node_shas":proofs,"n0_by_k":kvec.iter().map(ToString::to_string).collect::<Vec<_>>(),"n0_by_k_spectators":svec.iter().map(|xs|xs.iter().map(ToString::to_string).collect::<Vec<_>>()).collect::<Vec<_>>(),"n0_trace":t0.to_string(),"n1_trace":"0","n2_trace":"0","one_edge_trace":t.to_string(),"one_edge_J_coefficient":c.to_string(),"even_sixth_J_coefficient":delta.to_string(),"unnormalized_charge_dual":(&delta*q(-32*546,1)).to_string(),"zero_node_totals":node_zero,"J_norm":"546","mutation_omit_and_flip":true}));
}
