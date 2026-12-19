use std::{collections::BTreeMap,fs};
const Q:[i64;9]=[1,-2,2,-2,2,-2,2,-2,2];
const P:i64=65521;
fn r(x:i64)->i64{x.rem_euclid(P)}
fn inv(mut x:i64)->i64{assert_ne!(r(x),0);let(mut y,mut e)=(1,P-2);while e!=0{if e%2==1{y=r(y*x)}x=r(x*x);e/=2}y}
fn cub(f:impl Fn(usize,usize,i64)->i64,qs:[i64;9],mixed:bool)->i64{
 let mut n=0;
 for i in 0..9{
  n=r(n+3*r(f(i,i,0))*inv(qs[i]*qs[i]));
  for j in i+1..9{if mixed{
   n=r(n+r(r(f(i,j,1)+f(i,j,-1))*inv(2)-f(i,i,0)-f(j,j,0))*inv(r(qs[i]*qs[j])));
  }}
 }
 r(4*inv(99)*n)
}
fn main(){
 let args:Vec<_>=std::env::args().collect();
 let nodes:Vec<_>=(0..9).flat_map(|i|(i..9).flat_map(move|j|if i==j{vec![(i,j,0)]}else{vec![(i,j,1),(i,j,-1)]})).collect();
 let mut read=BTreeMap::new();let mut ids=[false;81];let mut nul=0;
 for p in &args[1..]{
  for l in fs::read_to_string(p).unwrap().lines(){
   let fields:Vec<_>=l.splitn(6,' ').collect();
   let x=|j:usize,prefix:&str|fields[j].strip_prefix(prefix).unwrap().parse::<i64>().unwrap();
   let ix=x(0,"node=")as usize;let i=x(1,"i=")as usize;let j=x(2,"j=")as usize;let t=x(3,"t=");let q=x(4,"q=");
   assert!(!ids[ix]);ids[ix]=true;assert_eq!(nodes[ix],(i,j,t));assert_eq!(q,Q[i]+t*t*Q[j]);
   let (nums,tail)=fields[5].strip_prefix("sum=[").unwrap().split_once("] total=").unwrap();
   let ns:Vec<i64>=nums.split(", ").map(|v|v.parse().unwrap()).collect();assert_eq!(ns.len(),3);
   assert!(ns.iter().all(|&n|(0..P).contains(&n)));
   let tot:i64=tail.split(' ').next().unwrap().parse().unwrap();assert_eq!(tot,r(ns.iter().sum()));
   if q==0{nul+=1;}
   assert!(read.insert((i,j,t),[ns[0],ns[1],ns[2],tot]).is_none());
  }
 }
 assert!(ids.iter().all(|&p|p));
 let whole=|i,j,t|read[&(i,j,t)][3];
 let a=cub(whole,Q,true);
 let parts:[i64;3]=std::array::from_fn(|p|cub(|i,j,t|read[&(i,j,t)][p],Q,true));
 assert_eq!(a,r(parts.iter().sum()));
 let plant=|i:usize,j:usize,t:i64|{
  let mut z=[0i64;9];z[i]=1;if j!=i{z[j]=t;}
  5*z[0].pow(4)+7*z[0].pow(2)*z[1].pow(2)+11*z[0].pow(3)*z[1]+13*z[3].pow(2)*z[8].pow(2)
 };
 let pp=cub(plant,Q,true);assert_eq!(pp,r(33*inv(99))); // 60−14−13
 assert_ne!(pp,cub(plant,Q.map(i64::abs),true));assert_ne!(pp,cub(plant,Q,false));
 let wrong_sign=|i,j,t|plant(i,j,if t==-1{1}else{t});assert_ne!(pp,cub(wrong_sign,Q,true));
 println!("PASS 81 unique nodes, {nul} null probes, all per-node total and q identities; planted signed monomial rule and 3 mutants");
 println!("a={a}, three input-order parts={parts:?}, 2a+81={}; |q| mutation {}, omitted mixed {}",r(2*a+81),cub(whole,Q.map(i64::abs),true),cub(whole,Q,false));
}
