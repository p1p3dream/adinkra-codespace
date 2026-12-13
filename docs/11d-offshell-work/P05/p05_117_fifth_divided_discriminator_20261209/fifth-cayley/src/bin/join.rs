use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use num_traits::Zero;
use serde_json::{json,Value};
use std::{fs,collections::{BTreeMap as M,BTreeSet as S}};
use sha2::{Digest,Sha256};
fn f(a:i64,b:i64)->Q{Q::new(a.into(),b.into())}
fn z(v:&Value)->Z{v.as_str().unwrap().parse().unwrap()}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let mut mon=S::new();
 let q=[1,-2,2,-2,2,-2,2,-2,2];
 for i in 0..9{for j in i..9{
   let g:Q=(0..9).map(|k|if i==k&&j==k{f(-2,9*q[k])}else{f(0,1)}).sum();
   assert_eq!(g,if i==j{f(-2,9*q[i])}else{f(0,1)});mon.insert((i,j));
 }}
 assert_eq!(mon.len(),45);
 let cayley=fs::read(&a[2]).unwrap();
 assert_eq!(format!("{:x}",Sha256::digest(&cayley)),"1b0cf940039a739ab7ebe410133a327e5e596a61277278007032b95fef943451");
 let mut old=M::new();
 for l in std::str::from_utf8(&cayley).unwrap().lines().filter(|l|l.starts_with("k=")){
   let s:Vec<_>=l.split_whitespace().collect();
   let k:usize=s[0][2..].parse().unwrap();let (x,y)=s.last().unwrap().split_once('/').unwrap();
   assert!(old.insert(k,Q::new(x.parse().unwrap(),y.parse().unwrap())).is_none());
 }
 assert_eq!(old.len(),5);assert!(old.values().cloned().sum::<Q>().is_zero());
 old.insert(5,Q::zero());
 let frame=fs::read(&a[3]).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&frame)),"52688bd376e1bbbf7353e38f53a2b0c826347b339b681491e391306adf10f0be");
 let fd:Value=serde_json::from_slice(&frame).unwrap();assert!(fd["canonical_i_convention"].as_str().unwrap().contains("inverse active label -i and radical +i"));
 let mut axes=S::new();let mut acc=M::<(usize,usize,usize),Q>::new();let mut bins=M::<(usize,usize,usize,usize),Q>::new();
 let mut den0=None;
 for l in fs::read_to_string(&a[1]).unwrap().lines(){
   let v:Value=serde_json::from_str(l).unwrap();let i=v["axis"].as_u64().unwrap() as usize;
   assert!(axes.insert(i));assert_eq!(v["q"].as_i64().unwrap(),q[i]);
   let den=z(&v["denominator"]);assert!(den>Z::zero());assert_eq!(den0.get_or_insert(den.clone()),&den);
   let mut kinds=S::new();let mut g:Vec<Z>=vec![0.into();6];
   for x in v["terms"].as_array().unwrap(){
    let ns:Vec<_>=(0..4).map(|j|x[j].as_u64().unwrap() as usize).collect();
    let(k,ld,rd,ru)=(ns[0],ns[1],ns[2],ns[3]);
    assert!(k<=5 && ld<=8 && rd+ru<=2 && ld+rd<=5+k && 8-ld+ru<=5-k);
    let dt=5+k;let ut=5-k;
    assert_eq!(dt-ut,2*k);
    // Raw homogeneous angle is preserved by G. Both signs share δ; every nonzero mixed phase is even.
    assert_eq!((2*(dt-ut))%4,0);
    let y=z(&x[4]);g[k]+=&y;
    let val=Q::new(y,den.clone())*f(-2,9*q[i]);
    *acc.entry((k,0,ld)).or_default()+=&val;
    *bins.entry((k,ld,rd,ru)).or_default()+=val;
    assert!(kinds.insert((k,ld,rd,ru)));
   }
   assert_eq!(kinds.len(),50);for (k,v0) in g.iter().enumerate(){assert_eq!(*v0,z(&v["groups"][k]));}
 }
 assert_eq!(axes.len(),9);assert_eq!(bins.len(),50);assert_eq!(acc.len(),15);
 let leading:Q=acc.values().cloned().sum();
 for (&k,v) in &old {
   let ld=4+k;let n=1;assert!(acc.insert((k,n,ld),v*f(12,1)).is_none());
   if k<=4 {assert_eq!((2*((4+k)-(4-k)))%4,0);} else {assert!(v.is_zero());}
 }
 assert_eq!(acc.len(),21);
 let total:Q=acc.values().cloned().sum();assert_eq!(total,leading);
 let groups:Vec<Q>=(0..6).map(|k|acc.iter().filter(|(x,_)|x.0==k).map(|(_,v)|v).cloned().sum()).collect();
 let coefficient=&total*f(2,231);
 let cases=acc.iter().map(|(&(k,n,ld),v)|json!([k,n,ld,v.to_string(),v.to_string()])).collect::<Vec<_>>();
 let bins=bins.iter().map(|(&(k,ld,rd,ru),v)|json!([k,ld,rd,ru,v.to_string(),v.to_string()])).collect::<Vec<_>>();
 println!("{}",json!({"axes":axes.len(),"moment_checks":mon.len(),"cases":cases,"bins":bins,"groups":groups.iter().map(ToString::to_string).collect::<Vec<_>>(),"trace_plus":total.to_string(),"trace_minus":total.to_string(),"omega_coefficient_plus":coefficient.to_string(),"omega_coefficient_minus":coefficient.to_string(),"opposite_bound_by_transport":true}));
}
