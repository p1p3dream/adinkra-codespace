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
fn exp(i:usize,d:u8,e:&mut [u8;9],all:&mut Vec<[u8;9]>){
 if i==8{e[i]=d;let t=|k:usize|e[1+2*k] as i32-e[2+2*k] as i32;if t(0)==0&&t(1)==t(2)&&t(1)==t(3){all.push(*e);}return;}
 for n in 0..=d{e[i]=n;exp(i+1,d-n,e,all);}
}
fn moment(e:&[u8;9],s:usize)->Q{
 let mut m=q((-2i64).pow(s as u32),1);
 for j in 0..s{m*=q(1,9+2*j as i64);}
 if e[0]%2!=0{return q(0,1);}
 for j in 0..e[0]/2{m*=q(1+2*i64::from(j),1);}
 for j in 0..4{let b=e[1+2*j];if b!=e[2+2*j]{return q(0,1);}
 for k in 1..=b{m*=q(2*i64::from(k),1);}}
 m
}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let s=a[1].parse::<usize>().unwrap();assert!([3,5].contains(&s));
 let pre=prefixes();let mut exps=vec![];exp(0,2*s as u8,&mut [0;9],&mut exps);
 let mut rows=BTreeMap::new();
 for f in fs::read_dir(&a[2]).unwrap(){let p=f.unwrap().path();let (data,ph)=pin(p.to_str().unwrap());
 let e:V=serde_json::from_str(&data).unwrap();let x=v(&e["v"]);let qv=e["q"].as_i64().unwrap();
 if qv==0{continue;}let mut z=[0i64;9];z[0]=x[0];for j in 0..4{z[1+2*j]=x[1+2*j]+x[2+2*j];z[2+2*j]=2*(x[2+2*j]-x[1+2*j]);}
 let y=extract(&e,&pre)[s].iter().sum::<Q>()/q(qv.pow((6-s)as u32),1);
 assert!(rows.insert(z,(y,ph)).is_none());
 }
 let dim=exps.len();
 let mut piv=vec![None::<(Vec<Q>,Vec<Q>)>;dim];
 let mut rank=0;
 let n=rows.len();
 for (i,z) in rows.keys().enumerate(){
 let mut a:Vec<Q>=exps.iter().map(|pow|q(z.iter().zip(pow).map(|(x,&u)|x.pow(u as u32)).product(),1)).collect();
 let mut c=vec![q(0,1);n];c[i]=q(1,1);
 for j in 0..dim{let t=a[j].clone();if t.is_zero(){continue;}
 if let Some((x,y))=&piv[j]{for k in j..dim{a[k]-=&t*&x[k];}for k in 0..n{c[k]-=&t*&y[k];}}
 else{for k in j..dim{a[k]/=&t;}for q in &mut c{*q/=&t;}piv[j]=Some((a,c));rank+=1;break;}
 }}
 let mut dst:Vec<_>=exps.iter().map(|x|moment(x,s)).collect();let mut comb=vec![q(0,1);n];let mut bad=vec![];
 for j in 0..dim{if dst[j].is_zero(){continue;}let f=dst[j].clone();if let Some((a,c))=&piv[j]{
 for k in j..dim{dst[k]-=&f*&a[k];}
 for k in 0..n{comb[k]+=&f*&c[k];}}
 else{bad.push(j);}}
 if !bad.is_empty(){println!("{}",json!({"s":s,"rank":rank,"dimension":dim,"n":n,"missing_pivots":bad}));return;}
 for ex in &exps{let z:Q=rows.keys().zip(&comb).map(|(a,c)|c*q(a.iter().zip(ex).map(|(k,&v)|k.pow(v as u32)).product(),1)).sum();assert_eq!(z,moment(ex,s));}
 let total:Q=rows.values().zip(&comb).map(|((v,_),w)|v*w).sum();
 let terms=rows.iter().zip(&comb).filter(|(_,(c))|!c.is_zero()).map(|((k,(_,h)),c)|json!([k,h,c.to_string()])).collect::<Vec<_>>();
 println!("{}",json!({"s":s,"rank":rank,"dimension":dim,"n":n,"zero_moment_checks":dim,"terms":terms,"a":total.to_string(),"no_new_physics":true}));
}
