use num_rational::BigRational as Q;use sha2::{Digest,Sha256};use serde_json::{Value,json};
use std::{collections::{BTreeMap as M,BTreeSet as S},env,fs};
fn q(a:i64)->Q{Q::from_integer(a.into())}fn rat(x:&Value,i:usize)->Q{Q::new(x[i].as_str().unwrap().parse().unwrap(),x[i+1].as_str().unwrap().parse().unwrap())}
fn pin(p:&str,h:&str)->Value{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),h);serde_json::from_slice(&b).unwrap()}
type Key=[i64;7];
fn ser(v:&Q)->[String;2]{[v.numer().to_string(),v.denom().to_string()]}
fn main(){let a:Vec<_>=env::args().collect();
let bank=pin(&a[1],"f60a81405681950aeb854b2826ad2c8b19740e5450a99258af81cad63ab6949f");
let mut requests=S::new();let mut plan=vec![];
for ax in bank["axes"].as_array().unwrap(){
 let i=ax["axis"].as_i64().unwrap();let alpha=ax["square"].as_i64().unwrap();let wt=Q::new((-2).into(),(9*alpha).into());
 for (name,k,dx,dy,sign) in [("Dd_theta_theta_half",1,0,0,1),("Dd_theta_lambda",1,1,0,1),("Dd_lambda_lambda",1,2,0,1),
 ("Du_theta_theta_sym_half",0,0,0,1),("Du_thetaDown_lambdaUp",0,0,1,-1),("Du_thetaUp_lambdaDown",0,1,0,1),("Du_lambda_lambda",0,1,1,-1),("Du_lambda_lambda",0,0,0,-2*alpha)]{
 for z in ax[name].as_array().unwrap(){let [r,u,m]=std::array::from_fn(|n|z[n].as_i64().unwrap());
 assert_eq!(r+16-i64::from((m as u16).count_ones()),5+2*k);
 let key=[i,k,r,u,m,dx,dy];requests.insert(key);plan.push((key,i,name,&wt*q(sign)*rat(z,3)));}
 }
}
let s=requests.iter().map(|x|x.iter().map(|y|y.to_string()).collect::<Vec<_>>().join("\t")+"\n").collect::<String>();
if a.len()==3{fs::write(&a[2],s.as_bytes()).unwrap();println!("{} unique requested native coefficient/derivative addresses; {} signed summands; checksum {:x}",requests.len(),plan.len(),Sha256::digest(s.as_bytes()));return}
assert_eq!(fs::read_to_string(&a[2]).unwrap(),s);let mut vals=M::new();
for l in fs::read_to_string(&a[3]).unwrap().lines().filter(|l|!l.starts_with('#')&&!l.is_empty()){
let t:Vec<_>=l.split_whitespace().collect();assert_eq!(t.len(),9);
let k:Key=std::array::from_fn(|i|t[i].parse().unwrap());
assert!(requests.contains(&k));assert!(vals.insert(k,Q::new(t[7].parse().unwrap(),t[8].parse().unwrap())).is_none());}
assert_eq!(vals.len(),requests.len());let mut by=M::new();let mut levels=[q(0),q(0)];let mut axterms=M::new();
for (key,i,name,c) in plan{let s=c*&vals[&key];*by.entry((i,name,key[5],key[6])).or_insert_with(||q(0))+=&s;*axterms.entry((i,key[1])).or_insert_with(||q(0))+=&s;levels[key[1] as usize]+=&s;}
println!("{}",json!({"unique":vals.len(),"sha_requested":format!("{:x}",Sha256::digest(s.as_bytes())),"fixed_order_zero":ser(&levels[0]),"fixed_order_one_before_normal_transport":ser(&levels[1]),"if_seed_z_equals_curve_delta":ser(&(&levels[0]+&levels[1])),"if_seed_z_minus_curve_delta":ser(&(&levels[0]-&levels[1])),"axis_by_seed_order":axterms.into_iter().map(|((i,k),v)|json!([i,k,ser(&v)])).collect::<Vec<_>>(),"details":by.into_iter().map(|((i,n,x,y),v)|json!([i,n,x,y,ser(&v)])).collect::<Vec<_>>()}));
}
