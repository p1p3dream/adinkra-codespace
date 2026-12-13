use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use num_traits::Zero;
use serde_json::{json,Value};
use sha2::{Digest,Sha256};
use std::{fs,collections::BTreeMap};
fn pin(p:&str,s:&str)->String{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),s);String::from_utf8(b).unwrap()}
fn z(v:&Value)->Z{v.as_str().unwrap().parse().unwrap()}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let g=pin(&a[1],"c2f24bd00b1381c6af2a76cb71ce495f530f92a31bf7360eb196260f5cb7e612");
 let g=g.lines().map(|l|l.split('\t').map(|x|x.parse::<i64>().unwrap()).take(9).collect::<Vec<_>>()).collect::<Vec<_>>();assert_eq!(g.len(),2241);
 let t=pin(&a[2],"1407aa335bee131bd938efbfe7fbda12b33c7bd340d1409195da9224a5220499");
 let mut r=t.lines().map(|l|{let a=l.split('\t').map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>();(a[0] as usize,Q::new(a[1].into(),a[2].into()))}).collect::<BTreeMap<_,_>>();assert_eq!(r.len(),77);
 let mut s:Vec<Q>=vec![Q::zero();6];let mut d=None;
 for l in fs::read_to_string(&a[3]).unwrap().lines(){
   let v:Value=serde_json::from_str(l).unwrap();let i=v["node"].as_u64().unwrap() as usize;
   let x=v["coordinate"].as_array().unwrap().iter().map(|v|v.as_i64().unwrap()).collect::<Vec<_>>();assert_eq!(g[i],x);
   assert_eq!(v["q"].as_i64().unwrap(),x.iter().zip([1,-2,2,-2,2,-2,2,-2,2]).map(|(x,q)|x*x*q).sum::<i64>());
   let den=z(&v["denominator"]);assert!(den>Z::zero());assert_eq!(d.get_or_insert(den.clone()),&den);
   let w=r.remove(&i).expect("unexpected or repeated node");let g=v["groups"].as_array().unwrap();assert_eq!(g.len(),6);
   for k in 0..6{s[k]+=&w*Q::new(z(&g[k]),den.clone());}
 }
 let t:Q=s.iter().cloned().sum();
 println!("{}",json!({"trace_K_M5_constant":t.to_string(),"b5_constant":(t/Q::from_integer(7.into())).to_string(),"missing_node_b5_weights":r.into_iter().map(|(i,w)|(i,(w/Q::from_integer(7.into())).to_string())).collect::<Vec<_>>(),"groups":s.iter().map(ToString::to_string).collect::<Vec<_>>(),"nodes":77}));
}
