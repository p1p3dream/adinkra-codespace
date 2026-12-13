use serde_json::{json,Value};
use sha2::{Digest,Sha256};
use std::{collections::{BTreeMap as M,BTreeSet as S},fs,path::Path};
const LEDGER:&str="cf559c2121fa64a0073521cdb2c3e8940a5bf58cf2aee21c824884e66586ff3e";
const TOR:&str="d87bc69207a74054e8d840ad172320b316f725c1a4689a4597eb58d761531d48";
type W=[i32;5];
type Key=(u8,Vec<u16>,u8);
fn sha(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn pin(p:impl AsRef<Path>,q:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(sha(&b),q);b}
fn gcd(mut a:i128,mut b:i128)->i128{while b!=0{(a,b)=(b,a%b)}a.abs()}
fn slots(t:u64)->&'static [u32]{match t{44=>&[1,1,1,2,2],84=>&[1,1,1,1,4],128=>&[1,1,1,1,2],_=>panic!()}}
fn word(m:u16)->Vec<u8>{(0..11).filter(|&a|m>>a&1==1).collect()}
fn count(w:&mut W,j:u8){
 if j==0{return}
 if j<=5{w[(j-1) as usize]+=2}else{w[(j-6) as usize]-=2}
}
fn weights((ext,body,s):&Key,spin:bool)->W{
 let mut w=[0;5];count(&mut w,*ext);
 for &a in body{for i in word(a){count(&mut w,i)}}
 if spin{for (i,w)in w.iter_mut().enumerate(){*w+=if s>>i&1==0{1}else{-1};}}
 w
}
// 2 times a Chevalley raising operator in the signed null basis.
// Compute exterior signs from inversion parity after replacement,
// and the adjacent Fock transfers directly in the occupation basis.
fn on_vector(x:u8,r:u8)->Option<(u8,i128)>{
 assert!((1..=5).contains(&r));
 if r<5{
  if x==r+1 {Some((r,2))}
  else if x==r+5{Some((r+6,-2))}
  else{None}
 }else if x==0{Some((5,2))}
 else if x==10{Some((0,-2))}
 else{None}
}
fn on_spin(s:u8,r:u8)->Option<(u8,i128)>{
 let b=1<<(r-1);
 if s&b==0{return None}
 // Metric Clifford convention: annihilation gives +2. Moving the
 // adjacent creator past this occupied bit contributes a minus.
 // For the short root, the volume operator contributes the same minus.
 if r==5{return Some((s^b,-2))}
 let n=b<<1;
 if s&n!=0{return None}
 Some((s^b^n,-2))
}
fn add(a:&mut M<Key,i128>,k:Key,c:i128){
 let r=a.entry(k.clone()).or_insert(0);*r=r.checked_add(c).unwrap();
 if *r==0 {a.remove(&k);}
}
fn sorted_masks(mut v:Vec<u16>,ds:&[u32])->Vec<u16>{
 for d in 1..=5{
  let lo=ds.partition_point(|&x|x<d);let hi=ds.partition_point(|&x|x<=d);v[lo..hi].sort_unstable();
 }v
}
fn check_raise(terms:&M<Key,i128>,ds:&[u32],spin:bool,r:u8)->usize{
 let mut sum=M::new();let mut moves=0;
 for ((e,slots,s),&n) in terms{
  if let Some((f,q))=on_vector(*e,r){add(&mut sum,(f,slots.clone(),*s),n*q);moves+=1;}
  for (i,&m)in slots.iter().enumerate(){
   let base=word(m);
   for (j,&u)in base.iter().enumerate(){
    if let Some((v,q))=on_vector(u,r){
     if base.contains(&v){continue}
     let mut w=base.clone();w[j]=v;
     let inversions=w.iter().enumerate().map(|(i,&x)|w[i+1..].iter().filter(|&&q|q<x).count()).sum::<usize>();
     let mut b=slots.clone();
     b[i]=w.into_iter().map(|x|1u16<<x).sum();
     let c=if inversions%2==0{n*q}else{-n*q};
     add(&mut sum,(*e,sorted_masks(b,ds),*s),c);moves+=1;
    }
   }
  }
  if spin{if let Some((t,q))=on_spin(*s,r){add(&mut sum,(*e,slots.clone(),t),n*q);moves+=1;}}
 }
 assert!(sum.is_empty(),"root {r} leaves {sum:?}");moves
}
fn main(){
 let a:Vec<_>=std::env::args().collect();let p=Path::new(&a[1]);let rec:Value=serde_json::from_slice(&pin(p.join("relations.json"),LEDGER)).unwrap();
 let tor:Value=serde_json::from_slice(&pin(&a[2],TOR)).unwrap();assert_eq!(rec["ambient_tor_sha"],TOR);
 let mut expect=M::new();
 for t in tor["towers"].as_array().unwrap(){
  let tag=t["tower"].as_str().unwrap().parse::<u64>().unwrap();
  for p in t["tor"][1]["summands"].as_array().unwrap(){
   assert_eq!(p[1],1);let w:W=serde_json::from_value(p[0].clone()).unwrap();assert!(expect.insert((tag,w),t["initial_doubled"].clone()).is_none());
  }
 }
 let mut totals=vec![];let mut count=0;let mut all=S::new();
 for case in rec["relations"].as_array().unwrap(){
  let t=case["tower"].as_u64().unwrap();let w:W=serde_json::from_value(case["mu"].clone()).unwrap();
  assert_eq!(case["lambda"],expect.remove(&(t,w)).unwrap());
  let name=case["file"].as_str().unwrap();assert!(all.insert(name));assert!(!name.contains('/'));
  let b=pin(p.join("relations").join(name),case["sha256"].as_str().unwrap());
  let raw=std::str::from_utf8(&b).unwrap();let mut lines=raw.lines();assert_eq!(lines.next().unwrap(),"outer_vector\tsymmetric_exterior_slot_masks\tspin_mask\tcoefficient");
  let mut m=M::new();let mut last=None;let mut first=0;let mut d=0;
  for row in lines{
   let [v,ms,s,n]:[&str;4]=row.split('\t').collect::<Vec<_>>().try_into().unwrap();
   let v=v.parse::<u8>().unwrap();assert!(v<11);
   let s=s.parse::<u8>().unwrap();assert!(s<32);if t!=128{assert_eq!(s,0);}
   let n=n.parse::<i128>().unwrap();assert_ne!(n,0);
   let ms:Vec<u16>=ms.split(',').map(|x|x.parse().unwrap()).collect();let ds=slots(t);
   assert_eq!(ms.len(),ds.len());for (&p,&d)in ms.iter().zip(ds){assert!(p<1<<11);assert_eq!(p.count_ones(),d)}
   assert_eq!(ms,sorted_masks(ms.clone(),ds));
   let z=(v,ms,s);assert!(last.as_ref().is_none_or(|k|k<&z));last=Some(z.clone());
   assert_eq!(weights(&z,t==128),w);assert!(m.insert(z,n).is_none());if count==0||m.len()==1 {first=n;}
   d=gcd(d,n);count+=1;
  }
  assert_eq!(d,1);assert!(first>0);
  assert_eq!(m.len(),case["terms"].as_u64().unwrap()as usize);
  let moves:Vec<_>=(1..=5).map(|r|check_raise(&m,slots(t),t==128,r)).collect();
  let c4:i32=w.iter().enumerate().map(|(i,x)|x*(x+2*(9-2*i as i32))).sum();assert_eq!(case["casimir_times_four"],c4);
  totals.push(json!({"tower":t,"mu":w,"file":name,"signed_sha":case["sha256"],"terms":m.len(),"primitive_gcd":d,"leading_sign":1,"quadratic_weight_casimir_times_four":c4,"raising_moves":moves,"zero_raising_residuals":5}));
 }
 assert!(expect.is_empty());assert_eq!(totals.len(),13);
 println!("{}",json!({"schema":"p05-origin-independent-highest-relation-read-v1","producer_ledger_sha":LEDGER,"tor_sha":TOR,"weighted_signed_terms_checked":count,"relations":totals,"physical_reads":0,"actual_kernel_reads":0,"scope":"weight, primitive normalization, exterior/Clifford raising on each deposited stencil; no source projection reconstruction or actual map into Y/mY"}));
}
