use std::{fs,collections::BTreeMap};use num_bigint::BigInt as Z;use num_rational::BigRational as Q;use num_traits::Zero;use serde_json::{Value as V,json};use sha2::{Sha256,Digest};
fn q(a:i64,b:i64)->Q{Q::new(a.into(),b.into())}
fn z(v:&V)->Z{v.as_str().unwrap().parse().unwrap()}
fn integers(l:&str)->Vec<i64>{l.split_whitespace().map(|t|t.parse().unwrap()).collect()}
fn v(x:&V)->Vec<i64>{x.as_array().unwrap().iter().map(|x|x.as_i64().unwrap()).collect()}
fn pin(p:&str)->(String,String){let s=fs::read_to_string(p).unwrap();let h=format!("{:x}",Sha256::digest(s.as_bytes()));(s,h)}
// Independent exact closed binomial expansion for (1+z)^-2[(1+(1+z)^-1/2)/2]^8.
fn prefixes()->Vec<Vec<Q>>{let s=6;
let mut p=vec![q(0,1);s+1];
let choose=[1,8,28,56,70,56,28,8,1];
for (j,b) in choose.into_iter().enumerate(){let mut g=q(b,256);
for i in 0..=s{p[i]+=&g;g*=q(-(j as i64+4+2*i as i64),2*(i+1)as i64);}}
let mut out=vec![p];for l in 1..=12{let a=&out[l-1];out.push((0..=s).map(|i|(0..=i).map(|r|&a[i-r]*q(if r%2==0{1}else{-1},2*r as i64+1)).sum()).collect());}
assert_eq!(out[0][1],q(-4,1));assert_eq!(out[0][2],q(41,4));assert_eq!(out[0][3],q(-85,4));
assert!(out.iter().all(|a|a.iter().enumerate().all(|(n,b)|b*q(if n%2==0{1}else{-1},1)>q(0,1))));out}
fn extract(e:&V,pre:&[Vec<Q>])->Vec<Vec<Q>>{
 assert_eq!(e["order"],6);let den=z(&e["den"]);assert!(den>Z::from(0));
 let mut same=vec![vec![q(0,1);7];7];
 let a=e["splits"].as_array().unwrap();assert_eq!(a.len(),7);
 for(k,row)in a.iter().enumerate(){let r=row.as_array().unwrap();assert_eq!(r.len(),7);
 let mut byk=Z::from(0);
 for (n,angle) in r.iter().enumerate(){let t=angle.as_array().unwrap();assert_eq!(t.len(),13);
 for(l,num) in t.iter().enumerate(){let m=z(num);if m.is_zero(){continue;}assert!(k+n<=6&&l+2*n<=12);
 byk+=&m;
 let f=Q::new(m,den.clone());
 for b in 0..=n{same[6-b][k]+=&f*&pre[l][n-b]/&pre[l][n];}
 }}
 assert_eq!(byk,z(&e["nums"][k]));}
 same
}
type XP=[u8;7];
fn exp(i:usize,d:u8,e:&mut XP,all:&mut Vec<XP>){
 if i==6{e[i]=d;let t=|k:usize|e[1+2*k] as i32-e[2+2*k] as i32;if t(0)==t(1)&&t(1)==t(2){all.push(*e);}return;}
 for n in 0..=d{e[i]=n;exp(i+1,d-n,e,all);}
}
fn columns()->Vec<(usize,usize,XP)>{let mut h=vec![];
for m in 0..=2{let mut all=vec![];exp(0,2*m as u8,&mut[0;7],&mut all);for e in all{for i in 0..=6-m{h.push((i,6-m-i,e));}}}
assert_eq!(h.len(),91);h}
fn seven(e:&XP)->Q{
 if e[0]%2!=0{return q(0,1);}
 let mut m=q(1,1);
 for j in 0..e[0]/2{m*=q(1+2*i64::from(j),1);}
 for j in 0..3{let b=e[1+2*j];if b!=e[2+2*j]{return q(0,1);}for k in 1..=b{m*=q(2*i64::from(k),1);}}
 for j in 0..e.iter().copied().sum::<u8>()/2{m/=q(7+2*i64::from(j),1);}
 m
}
fn moment((i,j,e):&(usize,usize,XP))->Q{
 let m=e.iter().copied().sum::<u8>()/2;let mut w=q(64,1)*seven(e);
 for t in 0..*i{w*=q(t as i64+1,1);}
 for t in 0..(*j+m as usize){w*=q(7+2*t as i64,2);}
 for t in 0..6{w/=q(9+2*t as i64,2);}w
}
fn evaluate((i,j,e):&(usize,usize,XP),q2:i64,q7:i64,z:&[i64;7])->Q{
 q(q2.pow(*i as u32)*q7.pow(*j as u32)*z.iter().zip(e).map(|(x,&u)|x.pow(u as u32)).product::<i64>(),1)
}
fn reduce(mut w:Vec<Q>,p:&[Option<(Vec<Q>,Vec<Q>)>])->(Vec<Q>,Vec<Q>){
 let mut c=vec![q(0,1);49];let n=w.len();
 for j in 0..n{let f=w[j].clone();if f.is_zero(){continue;}if let Some((a,b))=&p[j]{for i in j..n{w[i]-=&f*&a[i];}for i in 0..49{c[i]+=&f*&b[i];}}}
 (w,c)
}
fn main(){
 let a:Vec<_>=std::env::args().collect();let pre=prefixes();let basis=columns();let (proof,sha0)=pin(&a[2]);let receipt:V=serde_json::from_str(&proof).unwrap();
 let mut train=BTreeMap::new();
 for y in receipt["terms"].as_array().unwrap(){assert!(train.insert(v(&y[0]),y[1].as_str().unwrap()).is_none());}
 let mut data=vec![];
 for f in fs::read_dir(&a[1]).unwrap(){let p=f.unwrap().path();let (s,h)=pin(p.to_str().unwrap());let e:V=serde_json::from_str(&s).unwrap();
 let x=v(&e["v"]);let qv=e["q"].as_i64().unwrap();let q2=2*(x[2]*x[2]-x[1]*x[1]);let q7=qv-q2;
 let mut z=[0i64;7];z[0]=x[0];for j in 0..3{z[1+2*j]=x[3+2*j]+x[4+2*j];z[2+2*j]=2*(x[4+2*j]-x[3+2*j]);}
 let test=basis.iter().map(|b|evaluate(b,q2,q7,&z)).collect::<Vec<_>>();
 let values=extract(&e,&pre).into_iter().flatten().collect::<Vec<_>>();
 data.push((x,h,test,values));}
 let n=basis.len();let mut piv=vec![None;n];let mut rk=0;
 for (x,h,w,y) in &data{if let Some(hh)=train.get(x){assert_eq!(h,*hh);let(mut w,x)=reduce(w.clone(),&piv);
 let j=w.iter().position(|x|!x.is_zero()).unwrap();let f=w[j].clone();for v in &mut w[j..]{*v/=&f;}
 piv[j]=Some((w,y.iter().zip(x).map(|(a,b)|(a-b)/&f).collect()));rk+=1;}}
 assert_eq!(rk,55);
 let mut passed=vec![];let mut out=vec![];
 for (x,h,w,y) in &data{if !train.contains_key(x){let(w,c)=reduce(w.clone(),&piv);
 if w.iter().any(|x|!x.is_zero()){out.push(x);continue;}
 assert_eq!(&c,y,"signed spectral misses at {x:?}");passed.push([json!(x),json!(h)]);
 }}
 println!("{}",json!({"basis_sha":sha0,"training":rk,"available":data.len(),"heldout_all_49_group_matches":passed.len(),"replayed_physical":false,"outside_restricted_rowspace":out,"tested_nodes":passed}));
}
