use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use serde_json::Value;
fn main(){
 let p=std::env::args().nth(1).unwrap();
 let j:Value=serde_json::from_slice(&std::fs::read(p).unwrap()).unwrap();
 assert_eq!(j["mode"],"exact k6/n0 only");assert_eq!(j["node"],0);assert_eq!(j["q"],1);assert_eq!(j["passed"],true);
 let bins=j["bins"].as_array().unwrap();assert_eq!(bins.len(),5);
 let sum:BigRational=bins.iter().enumerate().map(|(i,v)|{
  assert_eq!((v[0].as_u64(),v[1].as_u64(),v[2].as_u64()),(Some(0),Some(6),Some(4+i as u64)));
  let n=v[3].as_str().unwrap().parse::<BigInt>().unwrap();
  let d=v[4].as_str().unwrap().parse::<BigInt>().unwrap();assert!(d>0.into());
  BigRational::new(n,d)
 }).sum();
 let p=BigInt::from(65521);let a=sum.numer().mod_floor(&p);let b=sum.denom().mod_floor(&p);
 assert_ne!(b,0.into());let out=(a*b.modpow(&BigInt::from(65519),&p)).mod_floor(&p);
 println!("e0 n0 k6 sum={sum}, mod 65521={out}; neither node total nor b6");
}
