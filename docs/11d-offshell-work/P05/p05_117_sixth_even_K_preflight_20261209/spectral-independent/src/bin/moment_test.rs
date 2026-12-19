#![allow(dead_code,unused_imports)]
use std::{fs,collections::BTreeMap};use num_bigint::BigInt as Z;use num_rational::BigRational as Q;use num_traits::Zero;use serde_json::{Value as V,json};use sha2::{Sha256,Digest};
fn q(a:i64,b:i64)->Q{Q::new(a.into(),b.into())}
fn z(v:&V)->Z{v.as_str().unwrap().parse().unwrap()}
fn integers(l:&str)->Vec<i64>{l.split_whitespace().map(|t|t.parse().unwrap()).collect()}
fn v(x:&V)->Vec<i64>{x.as_array().unwrap().iter().map(|x|x.as_i64().unwrap()).collect()}
fn pin(p:&str)->(String,String){let s=fs::read_to_string(p).unwrap();let h=format!("{:x}",Sha256::digest(s.as_bytes()));(s,h)}
type XP=[u8;7];
fn exp(i:usize,d:u8,e:&mut XP,all:&mut Vec<XP>){
 if i==6{e[i]=d;let t=|k:usize|e[1+2*k] as i32-e[2+2*k] as i32;if t(0)==t(1)&&t(1)==t(2){all.push(*e);}return;}
 for n in 0..=d{e[i]=n;exp(i+1,d-n,e,all);}
}
fn columns(d:usize)->Vec<(usize,usize,XP)>{let mut h=vec![];
for m in 0..=2{let mut all=vec![];exp(0,2*m as u8,&mut[0;7],&mut all);for e in all{for i in 0..=d-m{h.push((i,d-m-i,e));}}}
h}
fn seven(e:&XP)->Q{
 if e[0]%2!=0{return q(0,1);}
 let mut m=q(1,1);
 for j in 0..e[0]/2{m*=q(1+2*i64::from(j),1);}
 for j in 0..3{let b=e[1+2*j];if b!=e[2+2*j]{return q(0,1);}for k in 1..=b{m*=q(2*i64::from(k),1);}}
 for j in 0..e.iter().copied().sum::<u8>()/2{m/=q(7+2*i64::from(j),1);}
 m
}
fn moment((i,j,e):&(usize,usize,XP),d:usize)->Q{
 let m=e.iter().copied().sum::<u8>()/2;let mut w=q((-2i64).pow(d as u32),1)*seven(e);
 for t in 0..*i{w*=q(t as i64+1,1);}
 for t in 0..(*j+m as usize){w*=q(7+2*t as i64,2);}
 for t in 0..d{w/=q(9+2*t as i64,2);}w
}
fn evaluate((i,j,e):&(usize,usize,XP),q2:i64,q7:i64,z:&[i64;7])->Q{
 q(q2.pow(*i as u32)*q7.pow(*j as u32)*z.iter().zip(e).map(|(x,&u)|x.pow(u as u32)).product::<i64>(),1)
}
fn independent(i:usize,j:usize,e:XP,d:usize)->Q{
 let mut b=BTreeMap::from([(e,1i64)]);
 for _ in 0..j{let mut c=BTreeMap::new();for(&a,&k)in &b{for t in 0..4{let mut z=a;if t==0{z[0]+=2;}else{z[2*t-1]+=1;z[2*t]+=1;}*c.entry(z).or_insert(0)+=k;}}b=c;}
 let num:i64=b.iter().map(|(x,z)|{
 if x[0]%2!=0||(0..3).any(|k|x[1+2*k]!=x[2+2*k]){return 0;}
 let pair=(1..=i).map(|x|2*x as i64).product::<i64>()*(0..x[0]/2).map(|x|1+2*x as i64).product::<i64>()*(0..3).map(|k|(1..=x[1+2*k]).map(|j|2*j as i64).product::<i64>()).product::<i64>();pair*z
 }).sum();
 q((-2i64).pow(d as u32)*num,(0..d).map(|j|9+2*j as i64).product())
}
fn main(){let mut n=0;for d in 2..=5{let b=columns(d);for &(i,j,e) in &b{assert_eq!(independent(i,j,e,d),moment(&(i,j,e),d));n+=1;}
 println!("degree {}: {} polar moments reproduce exact Wick expansion",2*d,b.len());}assert_eq!(n,194);}
