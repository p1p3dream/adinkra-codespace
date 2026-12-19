use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use serde_json::{json,Value};
use std::collections::BTreeMap;
fn z(v:&Value)->Z{v.as_str().unwrap().parse().unwrap()}
fn f(n:i64,d:i64)->Q{Q::new(n.into(),d.into())}
fn main(){
 let args:Vec<_>=std::env::args().collect();
 let mut rows=BTreeMap::new();
 let mut schema=None;
 for (ord,line) in std::fs::read_to_string(&args[1]).unwrap().lines().enumerate(){
  let v:Value=serde_json::from_str(line).unwrap();assert_eq!(v["node"].as_u64(),Some(ord as u64));
  let i=v["i"].as_u64().unwrap() as usize;let j=v["j"].as_u64().unwrap() as usize;let t=v["t"].as_i64().unwrap();
  assert!(i<=j && j<9 && (if i==j{t==0}else{t.abs()==2}));
  let den=z(&v["denominator"]);assert!(den>0.into());
  let mut groups:Vec<Z>=vec![0.into();4];let mut ids=vec![];
  for b in v["bins"].as_array().unwrap(){let a:Vec<_>=(0..4).map(|k|b[k].as_u64().unwrap() as usize).collect();groups[a[0]]+=z(&b[4]);ids.push(a);}
  assert_eq!(ids.len(),30);assert!(ids.windows(2).all(|w|w[0]<w[1]));assert_eq!(schema.get_or_insert(ids.clone()),&ids);
  assert!(groups.iter().enumerate().all(|(k,x)|*x==z(&v["groups"][k])));
  assert!(rows.insert((i,j,t),groups.into_iter().map(|n|Q::new(n,den.clone())).collect::<Vec<_>>()).is_none());
 }
 assert_eq!(rows.len(),81);
 let q=[1,-2,2,-2,2,-2,2,-2,2];
 let groups:Vec<Q>=(0..4).map(|k|{
  let mut a=f(0,1);
  for i in 0..9 {
   a+=&rows[&(i,i,0)][k]*f(3,q[i]*q[i]);
   for j in i+1..9 {
    a+=(&rows[&(i,j,2)][k]+&rows[&(i,j,-2)][k]-&rows[&(i,i,0)][k]*f(2,1)-&rows[&(j,j,0)][k]*f(32,1))*f(1,8*q[i]*q[j]);
   }
  } a*f(4,99)
 }).collect();
 let sum:Q=groups.iter().cloned().sum();println!("{}",json!({"nodes":81,"bins_per_node":30,"groups":groups.iter().map(ToString::to_string).collect::<Vec<_>>(),"trace_k":sum.to_string()}));
}
