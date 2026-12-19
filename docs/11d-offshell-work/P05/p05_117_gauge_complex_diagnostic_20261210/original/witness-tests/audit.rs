use num_bigint::BigInt as I;
use num_rational::BigRational as Q;
use num_traits::{One,Zero};
use num_integer::Integer;
use serde_json::Value;
use sha2::{Digest,Sha256};
use std::fs;
fn rat(x:&Value)->Q {Q::new(x[0].as_str().unwrap().parse().unwrap(),x[1].as_str().unwrap().parse().unwrap())}
fn determinant(mut a:Vec<Vec<I>>)->I{let n=a.len();let mut prev=I::one();let mut sign=I::one();
 for k in 0..n-1 {let Some(h)=(k..n).find(|i|!a[*i][k].is_zero()) else{return I::zero()};if h!=k{a.swap(h,k);sign=-sign}let head=a[k].clone();for row in &mut a[k+1..]{let c=row[k].clone();for j in k+1..n{let (quo,rem)=(&row[j]*&head[k]-&c*&head[j]).div_rem(&prev);assert!(rem.is_zero());row[j]=quo;}}prev=head[k].clone();}
 sign*&a[n-1][n-1]}
fn main(){let args:Vec<_>=std::env::args().collect();
 let bytes=fs::read(&args[1]).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&bytes)),"52688bd376e1bbbf7353e38f53a2b0c826347b339b681491e391306adf10f0be");let raw:Value=serde_json::from_slice(&bytes).unwrap();let e=&raw["actual_euler_trial"];assert_eq!(e["key"],serde_json::json!([0,1,15,32655]));let mut plus=Q::zero();let mut minus=Q::zero();let mut flipped=Q::zero();let terms=e["signed_inputs"].as_array().unwrap();assert_eq!(terms.len(),4);
 for t in terms {let q=rat(&t["plus_source"])*I::from(t["plus_op"].as_i64().unwrap());let r=rat(&t["minus_source"][0])*I::from(t["minus_op"].as_i64().unwrap());assert!(rat(&t["minus_source"][1]).is_zero());if t["kind"]=="normal-contraction"{flipped-=q.clone()}else{flipped+=q.clone()}plus+=q;minus+=r;}
 assert_eq!(plus,rat(&e["plus_equation"]));assert_eq!(minus,-plus.clone());assert_eq!(minus,rat(&e["minus_equation"][0]));assert_ne!(plus,flipped);let p=I::from(65521);assert!((plus.numer()-I::from(23599)*plus.denom()).mod_floor(&p).is_zero());println!("signed Euler input 4/4; plus 23599 mod 65521; opposite negates; wrong normal sign rejected");
 for (file,prime) in args[2..].iter().zip([65521u32,65537]){let s=fs::read_to_string(file).unwrap();let mut addrs=std::collections::BTreeSet::new();
 let a:Vec<Vec<I>>=s.lines().skip(1).map(|l|{let (key,r)=l.split_once('[').unwrap();let q:Vec<_>=key.split_whitespace().map(|x|x.parse::<u32>().unwrap()).collect();assert_eq!(q.len(),4);assert!(q[0]+16-q[2].count_ones()==q[3]);assert!(q[3]==1||q[3]==3||q[3]==5&&q[2]&32769==0);assert!(addrs.insert(q));let v:Vec<u32>=serde_json::from_str(&format!("[{}",r)).unwrap();assert_eq!(v.len(),22);v.into_iter().map(I::from).collect()}).collect();
 assert_eq!(a.len(),22);let mut b=a.clone();b[1]=b[0].clone();assert!(determinant(b).is_zero());let d=determinant(a).mod_floor(&I::from(prime));assert!(!d.is_zero());println!("22 distinct necessary gate rows; integral Bareiss residue {d} mod {prime}; duplicated-row mutation rejected");}}
