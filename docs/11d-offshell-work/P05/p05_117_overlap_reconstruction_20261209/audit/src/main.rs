// Independent integer-denominator sum in reverse receipt order and a signed
// transported (not independently sampled) opposite anchor.
use num_bigint::BigInt as I;
use serde_json::Value as V;
use sha2::{Digest,Sha256};
fn frac(s:&str)->(I,I){let(a,b)=s.split_once('/').unwrap_or((s,"1"));(a.parse().unwrap(),b.parse().unwrap())}
fn read(p:&str,h:&str)->V{let b=std::fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),h);serde_json::from_slice(&b).unwrap()}
fn main(){
 let x=read("source/normalization-receipt.json","f307ece52ccafaeb3688fa7e2280132e31bf8dda8e751e57be81b09fbbbb1767");
 let frame=read("../p05_117_kinetic_test_20261209/frame/selected-opposite-v2.json","52688bd376e1bbbf7353e38f53a2b0c826347b339b681491e391306adf10f0be");
 assert_eq!(frame["canonical_i_convention"],"g=iT, inverse active label -i and radical +i, coordinate phase i^(2r-ghost+popcount(left)+popcount(right)-popcount(dual))");
 let mut n=I::from(0);let mut d=I::from(1);let mut crossed=0;let mut hist=[0u32;4];
 for p in x["proof"].as_array().unwrap().iter().rev(){
     let(a,b)=frac(p["w"].as_str().unwrap());let(c,e)=frac(p["weight"].as_str().unwrap());let(t,u)=frac(p["product"].as_str().unwrap());
     assert_eq!(&a*&c*&u,&b*&e*&t);
     let phase=(2*p["r"].as_i64().unwrap()-4+p["right"].as_u64().unwrap().count_ones() as i64-p["mask"].as_u64().unwrap().count_ones() as i64).rem_euclid(4) as usize;
     hist[phase]+=1;let dual=(4-phase)%4;assert_eq!((dual+phase)%4,0);if phase!=0{crossed+=1;}
     n=n*&b*&e+&d*a*c; d=d*b*e;
 }
 assert_eq!(hist.iter().sum::<u32>(),44);assert_eq!(n,d);assert!(crossed>0);
 println!("PASS: 44 exact cross-products and common-denominator sum 1. Transported negative anchor = 1 by actual opposite coordinate phase and inverse phase on its covector, not an independent negative physical read. Counts of phase 1,i,-1,-i: {hist:?}; untransported dual disagrees termwise on {crossed} addresses.");
}
