use std::{fs,collections::BTreeMap as B};use sha2::{Sha256,Digest};use serde_json::{Value as V,json};use num_rational::BigRational as Q;use num_bigint::BigInt as Z;use num_traits::Zero;
fn sha(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn q(a:i64,b:i64)->Q{Q::new(a.into(),b.into())}
fn list(i:usize,n:usize,e:&mut[u8;7],ans:&mut Vec<[u8;7]>){if i==6{e[6]=n as u8;let d=[i32::from(e[1])-i32::from(e[2]),i32::from(e[3])-i32::from(e[4]),i32::from(e[5])-i32::from(e[6])];if d[0]==d[1]&&d[1]==d[2]{ans.push(*e);}return;}for k in 0..=n{e[i]=k as u8;list(i+1,n-k,e,ans);}}
fn read(s:&str)->Vec<i64>{s.split_whitespace().map(|i|i.parse().unwrap()).collect()}
fn expect(first:usize,pow:usize,last:[u8;7])->Q{
 let mut b=B::from([(last,1i64)]);
 for _ in 0..pow{let mut nb=B::new();for(&a,&t)in &b{for j in 0..4{let mut x=a;if j==0{x[0]+=2;}else{x[2*j-1]+=1;x[2*j]+=1;}*nb.entry(x).or_insert(0)+=t;}}b=nb;}
 let n:i64=b.iter().map(|(d,v)|{
 if d[0]%2!=0||(0..3).any(|k|d[1+2*k]!=d[2+2*k]){return 0;}
 let pair=(1..=first).map(|i|2*i as i64).product::<i64>()*(0..(d[0]/2)).map(|s|1+2*s as i64).product::<i64>()*(0..3).map(|k|(1..=d[1+2*k]).map(|j|2*j as i64).product::<i64>()).product::<i64>();
 pair*v
 }).sum();
 q(64*n,9*11*13*15*17*19)
}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let input=fs::read(&a[1]).unwrap();let h:V=serde_json::from_slice(&input).unwrap();
 let grid=fs::read_to_string(&a[2]).unwrap().lines().enumerate().map(|(i,l)|(read(l),i)).collect::<B<_,_>>();
 let mut available=B::new();for p in fs::read_dir(&a[3]).unwrap(){let b=fs::read(p.unwrap().path()).unwrap();let v:V=serde_json::from_slice(&b).unwrap();let x:Vec<i64>=v["v"].as_array().unwrap().iter().map(|i|i.as_i64().unwrap()).collect();assert!(available.insert(x,sha(&b)).is_none());}
 let module:V=serde_json::from_slice(&fs::read(&a[4]).unwrap()).unwrap();let poly:Vec<Z>=module["minimal_poly"].as_array().unwrap().iter().map(|v|v.as_str().unwrap().parse().unwrap()).collect();
 assert_eq!(poly.len(),13);let roots=[0i64,768,1536,1792,2688,3072,3840,4096,4608,5376,5760,6400];
 let mut prod=vec![Z::from(1)];
 for r in roots{let mut next=vec![Z::from(0);prod.len()+1];for(i,p)in prod.iter().enumerate(){next[i]-=p*r;next[i+1]+=p;}prod=next;}
 assert_eq!(poly,prod);assert_eq!((0..=12).step_by(2).filter(|l|roots.contains(&(128*l*(l+5)))).collect::<Vec<_>>(),vec![0,2,4]);
 let mut rule=B::new();let mut bank=vec![];
 for t in h["terms"].as_array().unwrap(){
 let v:Vec<i64>=t[0].as_array().unwrap().iter().map(|a|a.as_i64().unwrap()).collect();
 assert_eq!(available[&v],t[1].as_str().unwrap());
 let id=grid[&v];let w=t[2].as_str().unwrap().parse::<Q>().unwrap();assert!(!w.is_zero());
 assert!(rule.insert(id,w.clone()).is_none());
 let a2=2*(v[2]*v[2]-v[1]*v[1]);let mut last=[0i64;7];last[0]=v[0];
 for j in 0..3{last[1+2*j]=v[3+2*j]+v[4+2*j];last[2+2*j]=2*(v[4+2*j]-v[3+2*j]);}
 let b2=last[0]*last[0]+(0..3).map(|j|last[1+2*j]*last[2+2*j]).sum::<i64>();
 bank.push((a2,b2,last,w));}
 assert_eq!(rule.len(),55);
 let mut checks=0;let mut mutation=0;
 for m in 0..=2{let mut ex=vec![];list(0,2*m,&mut[0;7],&mut ex);
 for e in ex{for i in 0..=6-m{let j=6-m-i;
 let terms:Vec<Q>=bank.iter().map(|(a,b,v,w)|w*q(a.pow(i as u32)*b.pow(j as u32)*v.iter().zip(e).map(|(x,y)|x.pow(y as u32)).product::<i64>(),1)).collect();
 let want=expect(i,j,e);let got:Q=terms.iter().cloned().sum();assert_eq!(want,got);
 if let Some(u)=terms.iter().find(|x|!x.is_zero()){assert_ne!(&got-u,got);assert_ne!(&got-u*q(2,1),got);mutation+=1;}
 checks+=1;
 }}}
 assert_eq!(checks,91);
 let wstr=rule.iter().map(|(i,t)|format!("{i}\t{}\t{}\n",t.numer(),t.denom())).collect::<String>();
 fs::write(&a[5],&wstr).unwrap();
 println!("{}",json!({"accepted_moments":true,"source_harmonic_receipt_sha":sha(&input),"weighted_nodes":rule.len(),"exact_wick_expansion_checks":checks,"moment_omit_and_sign_mutation_checks":mutation,"allowed_harmonic_degrees":[0,2,4],"reduced_weights_sha":sha(wstr.as_bytes())}));
}
