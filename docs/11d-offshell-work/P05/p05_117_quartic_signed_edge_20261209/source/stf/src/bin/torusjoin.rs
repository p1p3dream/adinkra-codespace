use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use num_traits::Zero;
use serde_json::{json, Value};
use std::{collections::BTreeMap,fs};
fn f(n:i64,d:i64)->Q{Q::new(n.into(),d.into())}
fn compositions(i:usize,n:u8,v:&mut [u8;9],out:&mut Vec<[u8;9]>){
 if i==8{v[8]=n;let d=|j:usize|v[j] as i16-v[j+1] as i16;if d(1)==0&&d(3)==d(5)&&d(5)==d(7){out.push(*v);}return}
 for k in 0..=n{v[i]=k;compositions(i+1,n-k,v,out);}
}
fn value(w:&[i64],v:&[u8;9])->Q{
 let mut x=[0;9];x[0]=w[0];
 for i in [1,3,5,7]{x[i]=w[i]+w[i+1];x[i+1]=2*(w[i+1]-w[i]);}
 f(v.iter().zip(x).map(|(&e,w)|w.pow(e.into())).product(),1)
}
fn mean(v:&[u8;9])->Q{
 if v[0]%2!=0||[1,3,5,7].into_iter().any(|i|v[i]!=v[i+1]){return Q::zero()}
 let odd=(1..v[0] as i64).step_by(2).product::<i64>();
 let pairs=[1,3,5,7].into_iter().map(|i|(1..=v[i] as i64).product::<i64>()*2i64.pow(v[i].into())).product::<i64>();
 f(-8*odd*pairs,9*11*13)
}
fn parse(s:&str)->Z{s.parse().unwrap()}
fn row(d:&str,id:usize,w:&[i64])->Option<Vec<Q>>{
 let r=fs::read_to_string(format!("{d}/{id:03}.json")).ok()?;
 let j:Value=serde_json::from_str(&r).unwrap();assert_eq!(j["node"].as_u64().unwrap() as usize,id);
 let c=j["coordinate"].as_array().unwrap().iter().map(|x|x.as_i64().unwrap()).collect::<Vec<_>>();assert_eq!(&c,w);
 let m=j["q"].as_i64().unwrap();assert_eq!(m,c[0]*c[0]+[1,3,5,7].into_iter().map(|i|2*(c[i+1]*c[i+1]-c[i]*c[i])).sum::<i64>());
 let d=parse(j["denominator"].as_str().unwrap());assert!(d>Z::zero());
 let g=j["groups"].as_array().unwrap().iter().map(|x|Q::new(parse(x.as_str().unwrap()),d.clone())).collect::<Vec<_>>();assert_eq!(g.len(),5);Some(g)
}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let w=fs::read_to_string(&a[1]).unwrap().lines().skip(1).map(|l|l.split('\t').map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>()).collect::<Vec<_>>();
 let mut coords=vec![];for (id,x) in w.iter().enumerate(){assert_eq!(id,x[0] as usize);coords.push(x[1..10].to_vec());}
 let weights=fs::read_to_string(&a[2]).unwrap().lines().map(|l|{let v=l.split('\t').map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>();(v[0] as usize,f(v[1],v[2]))}).collect::<BTreeMap<_,_>>();
 let mut mon=vec![];compositions(0,6,&mut [0;9],&mut mon);assert_eq!(mon.len(),47);
 for p in &mon{assert_eq!(weights.iter().map(|(&j,w)|w*value(&coords[j],p)).sum::<Q>(),mean(p));}
 let mut missing=vec![];
 let mut equations=vec![];
 let mut sum=vec![Q::zero();5];
 for (&id,b) in &weights {
  let vals=mon.iter().map(|p|value(&coords[id],p)).collect::<Vec<_>>();
  if let Some(y)=row(&a[3],id,&coords[id]) {
   for k in 0..5 {sum[k]+=&y[k]*b;}
   equations.push((vals,y)); 
  } else {missing.push(id);}
 }
 let mut piv=BTreeMap::<usize,(Vec<Q>,Vec<Q>)>::new();
 let reduce=|x:&mut Vec<Q>,y:&mut Vec<Q>,piv:&BTreeMap<usize,(Vec<Q>,Vec<Q>)>|{
  for (&i,(a,b)) in piv {
   let c=x[i].clone();if c.is_zero(){continue}
   for j in i..x.len(){x[j]-=&c*&a[j];}
   for k in 0..5{y[k]-=&c*&b[k];}
  }
 };
 for (mut x,mut y) in equations{
  reduce(&mut x,&mut y,&piv);
  if let Some(i)=x.iter().position(|x|!x.is_zero()){
   let c=x[i].clone();for j in i..x.len(){x[j]/=&c;}for k in 0..5{y[k]/=&c;}
   piv.insert(i,(x,y));
  } else { assert!(y.iter().all(Zero::is_zero),"basis self mismatch"); }
 }
 let mut checked=0;let mut unavailable=0;
 for (id,w) in coords.iter().enumerate(){
  if weights.contains_key(&id){continue}
  if let Some(mut y)=row(&a[3],id,w){
   let mut x=mon.iter().map(|p|value(w,p)).collect::<Vec<_>>();
   reduce(&mut x,&mut y,&piv);
   if x.iter().all(Zero::is_zero){assert!(y.iter().all(Zero::is_zero),"held-out interpolation mismatch node {id}");checked+=1;}
   else {unavailable+=1;}
  }
 }
 let trace=sum.iter().cloned().sum::<Q>();
 println!("{}",json!({"support_moments":mon.len(),"selected":weights.len(),"rank":piv.len(),"missing":missing,"exact_held_out_match":checked,"held_out_outside_selected_row_span":unavailable,"trace_K_M4":if missing.is_empty(){Some(trace.to_string())}else{None},"b4":if missing.is_empty(){Some((trace*f(1,7)).to_string())}else{None},"groups":if missing.is_empty(){Some(sum.iter().map(ToString::to_string).collect::<Vec<_>>())}else{None}}));
}
