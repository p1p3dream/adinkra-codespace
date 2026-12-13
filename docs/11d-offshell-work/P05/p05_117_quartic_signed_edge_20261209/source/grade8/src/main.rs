use std::{fs,process::Command,collections::{BTreeMap as B,BTreeSet as S}};
use serde_json::Value;use sha2::{Digest,Sha256};
fn check(f:&str,w:&str)->Vec<u8>{let x=fs::read(f).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&x)),w);x}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 check(&a[1],"8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796");
 let z=Command::new("gzip").args(["-dc",&a[1]]).output().unwrap();assert!(z.status.success());
 let j:Value=serde_json::from_slice(&z.stdout).unwrap();
 assert_eq!(j["coordinate_order"],serde_json::json!(["delta_power","radical_lambda_degree","active_right_mask","radical_theta_word","numerator","denominator"]));
 let mut stats=B::new();let mut phases=B::new();let mut keys=S::new();let mut k4=S::new();
 for x in j["entries"].as_array().unwrap(){
  let k=x[0].as_u64().unwrap() as i64;let r=x[1].as_u64().unwrap() as i64;let u=x[2].as_u64().unwrap() as u8;
  let l:Vec<_>=x[3].as_array().unwrap().iter().map(|a|a.as_u64().unwrap()).collect();
  assert!(l.windows(2).all(|x|x[0]<x[1]));assert!(l.iter().all(|&x|x<16));let m:u16=l.iter().map(|&x|1u16<<x).sum();
  assert_eq!(r+16-l.len()as i64,5+2*k);assert_eq!((u.count_ones()+m.count_ones())%2,0);
  let n=x[4].to_string();let d=x[5].to_string();assert!(n.trim_start_matches('-').bytes().all(|x|x.is_ascii_digit())&&n!="0");
  assert!(d.bytes().all(|x|x.is_ascii_digit())&&d!="0");
  assert!(keys.insert((k,r,u,m)));
  *stats.entry((k,r)).or_insert(0)+=1;
  let eye=(2*r-4+u.count_ones()as i64-m.count_ones()as i64).rem_euclid(4);
  assert_eq!(eye,(r-15+2*k+u.count_ones()as i64).rem_euclid(4));
  assert!(eye%2==0);
  if k==4 {k4.insert((r,u,m));*phases.entry((r,eye)).or_insert(0)+=1;}
 }
 let frame=check(&a[2],"52688bd376e1bbbf7353e38f53a2b0c826347b339b681491e391306adf10f0be");
 let f0:Value=serde_json::from_slice(&frame).unwrap();assert!(f0["canonical_i_convention"].as_str().unwrap().contains("inverse active label -i and radical +i"));
 let det=check(&a[3],"526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b");let d:Value=serde_json::from_slice(&det).unwrap();
 let mut dst=B::new();
 for x in d["literal_read"].as_array().unwrap(){let r=x[0].as_u64().unwrap()as i64;let u=x[1].as_u64().unwrap()as u8;let m=x[2].as_u64().unwrap()as u16;
 assert_eq!(r+16-m.count_ones()as i64,5);*dst.entry(r).or_insert(0)+=1;assert_eq!((u.count_ones()+m.count_ones())%2,0);}
 println!("seed orders/degrees {stats:?}, unique {}",keys.len());println!("k4 {} phased counts by (r, i exponent) {phases:?}; L44 counts {dst:?}",k4.len());
 let mut reach=B::new();for (&rout,&count) in &dst{for dl in 0..=4{
 let rin=rout+dl;if let Some(&n)=stats.get(&(4,rin)){reach.insert((rout,dl,rin,8-dl),(count,n));}
 }}
 println!("k4 all-down legal (r_out, lambda downs, r_in, theta downs): {reach:?}");
 for (r,u,m) in &k4{let sign=(2*r-4+u.count_ones()as i64-m.count_ones()as i64).rem_euclid(4);
  assert_eq!((sign+sign).rem_euclid(4),0);}
 assert!(phases.values().copied().sum::<usize>()==k4.len());
}
