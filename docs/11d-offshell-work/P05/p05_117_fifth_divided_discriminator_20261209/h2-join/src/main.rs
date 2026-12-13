use std::{fs,collections::{BTreeMap as B,BTreeSet as S}};
use serde_json::Value;use num_bigint::BigInt as Z;use num_rational::BigRational as Q;use sha2::{Digest,Sha256};
fn q(a:i64,b:i64)->Q{Q::new(a.into(),b.into())}
fn sha(x:&[u8])->String{format!("{:x}",Sha256::digest(x))}
type Ex=[u8;9];
fn pairing(ix:&[usize])->i64{if ix.is_empty(){return 1}let i=ix[0];let mut v=0;
 for j in 1..ix.len(){
  let k=ix[j];let gram=if i==0&&k==0{1}else if i>0&&k>0&&(i-1)/2==(k-1)/2&&i!=k{2}else{0};
  if gram!=0{let rem=(1..ix.len()).filter(|&x|x!=j).map(|x|ix[x]).collect::<Vec<_>>();v+=gram*pairing(&rem);}
 }v}
fn rec(i:usize,rem:u8,e:&mut Ex,out:&mut Vec<Ex>){
 if i==9{if rem==0 {let d:[i32;4]=std::array::from_fn(|j|e[1+2*j]as i32-e[2+2*j]as i32);if d[0]==0&&d[1]==d[2]&&d[2]==d[3]{out.push(*e);}}return}
 for n in 0..=rem{e[i]=n;rec(i+1,rem-n,e,out);}
}
fn moment(e:&Ex)->Q{let mut v=vec![];for(i,&k)in e.iter().enumerate(){v.extend(std::iter::repeat_n(i,k as usize));}assert_eq!(v.len(),4);q(4*pairing(&v),99)}
fn val(x:&[i64;9],e:&Ex)->i64{(0..9).map(|i|x[i].pow(e[i] as u32)).product()}
fn norm0(p:&str)->Q{let b=fs::read(p).unwrap();assert_eq!(sha(&b),"b7459adf03a583bdee8c751a7197fc372e68654f0aff0df0d34b8ec68a8b6d85");
let mut v=B::new();for l in std::str::from_utf8(&b).unwrap().lines(){let x:Vec<i64>=l.split_whitespace().map(|t|t.parse().unwrap()).collect();if x[0]!=0{break;}assert_eq!((x[1],x[2],x[3]),(0,0,0));assert!(v.insert(x[4]as u16,x[5]).is_none());}
let square:i64=v.iter().map(|(m,a)|{let z=v.get(&m.reverse_bits()).unwrap_or(&0);let h=if (0..16).filter(|i|m>>i&1!=0).map(|i|(i&5usize).count_ones()).sum::<u32>()%2==0{1}else{-1};a*z*h}).sum();
let n=q(square,2097152i64.pow(2));assert_eq!(n,q(546,1));println!("J(e0) normalized norm {n} from {} signed grade8 trace-dual terms; physical pull-through factor q³=-8 before eight halves",v.len());n}
fn rank(mut a:Vec<Vec<Q>>)->usize{let mut k=0usize;for j in 0..a[0].len(){let Some(p)=(k..a.len()).find(|&p|a[p][j]!=q(0,1))else{continue};a.swap(p,k);let d=a[k][j].clone();for c in j..a[0].len(){a[k][c]/=&d;}
 for p in k+1..a.len(){let d=a[p][j].clone();if d!=q(0,1){for c in j..a[0].len(){let n=d.clone()*&a[k][c];a[p][c]-=n;}}}k+=1;}k}
fn main(){
 let av:Vec<_>=std::env::args().collect();let mut grid=B::new();let gb=fs::read(&av[1]).unwrap();let wb=fs::read(&av[2]).unwrap();
 for l in std::str::from_utf8(&gb).unwrap().lines().skip(1){let n:Vec<i64>=l.split_whitespace().map(|x|x.parse().unwrap()).collect();let v:[i64;9]=n[1..10].try_into().unwrap();let a:[i64;9]=std::array::from_fn(|i|if i==0{n[1]}else{let j=(i-1)/2;let lo=n[2+2*j];let hi=n[3+2*j];if i%2==1{lo+hi}else{2*(hi-lo)}});
 assert_eq!(a[0]*a[0]+(0..4).map(|j|a[1+2*j]*a[2+2*j]).sum::<i64>(),n[10]);assert!(grid.insert(n[0]as usize,(a,n[10],v)).is_none());}
 assert_eq!(grid.len(),81);
 let mut ws=B::new();
 for l in std::str::from_utf8(&wb).unwrap().lines(){let x:Vec<i64>=l.split_whitespace().map(|x|x.parse().unwrap()).collect();assert_ne!(x[1],0);assert!(x[2]>0);assert!(ws.insert(x[0]as usize,q(x[1],x[2])).is_none());}
 assert_eq!(ws.len(),11);
 let mut all=vec![];rec(0,4,&mut[0;9],&mut all);assert_eq!(all.len(),17);
 let r=rank(grid.values().map(|(x,_,_)|all.iter().map(|e|q(val(x,e),1)).collect()).collect());
 assert_eq!(r,15);
 let sum=|w:&B<usize,Q>,e:&Ex|w.iter().map(|(i,a)|a*q(val(&grid[i].0,e),1)).sum::<Q>();
 let mut minus=0;let mut omit=0;
 for e in &all{let want=moment(e);assert_eq!(sum(&ws,e),want);
 let k=val(&grid[&0].0,e);minus+=usize::from(want.clone()-q(2*k,1)*&ws[&0]!=want);
 omit+=usize::from(want.clone()-q(k,1)*&ws[&0]!=want);}
 assert!(minus>0&&omit>0);
 println!("17 exact split quartic Wick moments; full candidate rank 15, 11 weights. Node0 sign flip breaks {minus} moment(s), omission breaks {omit}. Grid SHA {} weights SHA {}",sha(&gb),sha(&wb));
 let mut got=B::<usize,(Vec<Z>,Z)>::new();let mut pins=vec![];
 let want:S<_>=(0..6).flat_map(|k|(0..=8).flat_map(move|ld|(0..=2).flat_map(move|rd|(0..=2-rd).filter_map(move|ru|(ld+rd<=5+k&&8-ld+ru<=5-k).then_some((k,ld,rd,ru)))))).collect();
 assert_eq!(want.len(),50);
 for p in &av[4..]{
 let x=fs::read(p).unwrap();pins.push((p,sha(&x)));
 for l in std::str::from_utf8(&x).unwrap().lines(){if l.trim().is_empty(){continue;}
 let v:Value=serde_json::from_str(l).unwrap();
 let k=v["axis"].as_u64().unwrap()as usize;assert!(ws.contains_key(&k));assert_eq!(v["q"].as_i64().unwrap(),grid[&k].1);
 if let Some(c)=v.get("coordinate"){assert_eq!(c,&serde_json::json!(grid[&k].2));}
 let d:Z=v["denominator"].as_str().unwrap().parse().unwrap();assert!(d>Z::from(0));let mut g=vec![Z::from(0);6];let mut slots=S::new();
 for b in v["terms"].as_array().unwrap(){let ix=(b[0].as_u64().unwrap()as usize,b[1].as_u64().unwrap()as usize,b[2].as_u64().unwrap()as usize,b[3].as_u64().unwrap()as usize);
 assert!(slots.insert(ix));g[ix.0]+=b[4].as_str().unwrap().parse::<Z>().unwrap();}
 assert_eq!(slots,want);assert_eq!(v["groups"].as_array().unwrap().len(),6);
 for i in 0..6{assert_eq!(g[i],v["groups"][i].as_str().unwrap().parse::<Z>().unwrap());}
 if let Some(x)=got.insert(k,(g.clone(),d.clone())){assert_eq!(x,(g,d));}
 }}
 let missing:Vec<_>=ws.keys().filter(|i|!got.contains_key(i)).copied().collect();
 println!("received {}/11 nodes; missing {missing:?}; physical input pins {pins:?}",got.len());
 if !missing.is_empty(){return;}
 assert!(got.values().all(|(v,_)|v.iter().cloned().sum::<Z>()==Z::from(0)));println!("all 11 individual weighted-site sums also vanish exactly before weighting");
 let g:Vec<Q>=(0..6).map(|i|got.iter().map(|(k,(v,d))|&ws[k]*Q::new(v[i].clone(),d.clone())).sum()).collect();
 let avg:Q=g.iter().cloned().sum();let norm=norm0(&av[3]);let ratio=&avg/&norm;
 let (&node,(gg,dd))=got.iter().find(|(i,(v,_))|v.iter().any(|a|a!=&Z::from(0))&&ws[i]!=q(0,1)).unwrap();
 let order=gg.iter().position(|v|v!=&Z::from(0)).unwrap();
 let zap=Q::new(gg[order].clone(),dd.clone())*&ws[&node];
 assert_ne!(zap,q(0,1));let flip=&avg-&zap*q(2,1);assert_ne!(flip,avg);let omit=&avg-&zap;assert_ne!(omit,avg);
 println!("exact joined groups {g:?}; trace {avg}; norm {norm}; H2 coefficient {ratio}");
 println!("mutation witness node {node} k{order}: omit {omit}, reverse {flip}");
}
