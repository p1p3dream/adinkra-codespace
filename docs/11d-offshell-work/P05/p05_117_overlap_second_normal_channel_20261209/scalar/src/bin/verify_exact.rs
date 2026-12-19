// Independent direct cubature weights. Input is the signed integer-node receipt, not the physical evaluator.
use num_bigint::BigInt as Z;use num_rational::BigRational as Q;use serde_json::{Value,json};use std::{collections::BTreeSet,env,fs};
fn main(){let mut seen=BTreeSet::new();let mut tot=[Z::from(0),0.into(),0.into()];let mut d=None;let q=[1,-2,2,-2,2,-2,2,-2,2];
for f in env::args().skip(1){for line in fs::read_to_string(f).unwrap().lines(){let v:Value=serde_json::from_str(line).unwrap();let i=v["i"].as_u64().unwrap() as usize;let j=v["j"].as_u64().unwrap() as usize;let s=v["t"].as_i64().unwrap();assert!(i<9&&j<9&&i<=j&&if i==j{s==0}else{s==1||s== -1});assert!(seen.insert((i,j,s)));assert_eq!(q[i]+s*s*q[j],v["q"].as_i64().unwrap());
let w=if i==j {48/(q[i]*q[i])-(0..9).filter(|&k|k!=i).map(|k|16/(q[i]*q[k])).sum::<i64>()}else{8/(q[i]*q[j])};
let den:Z=v["denominator"].as_str().unwrap().parse().unwrap();if let Some(y)=&d{assert_eq!(y,&den)}else{d=Some(den)}
for k in 0..3{tot[k]+=v["groups"][k].as_str().unwrap().parse::<Z>().unwrap()*w;}
}}assert_eq!(seen.len(),81);let den=d.unwrap()*396;let a=Q::new(tot.iter().sum(),den);let resid=&a+&a+Q::from_integer(81.into());println!("{}",json!({"schema":"p05-signed-117-rational-second-gram","nodes":81,"b":"0","row6_column9":"0","a":a.to_string(),"linear_gram_residual":resid.to_string(),"relative_Bbeta_quadratic_coefficient":resid.to_string()}));}
