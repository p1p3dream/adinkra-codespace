#![allow(dead_code,unused_imports)]
mod raw;
use serde_json::{Value,json};
use sha2::{Digest,Sha256};
use std::{collections::{BTreeMap as M,BTreeSet as S,HashMap},fs,io::{Read,Write},process::Command};
const P:i64=65521;
const C:i64=41224;
const RT:i64=24297;
const N:i64=-(64*8192);
const D:i64=84*1811939328*16384;
const PACK_SHA:&str="e7a0713ebb7f981607ac68131c43c6be8115744b95669a0af440d1c35c934802";
const PARENT_SHA:&str="b1a95d28c270ed53b24aab91c130108695a2582c1e13a401c55454a153469aaf";
const RAW_ENGINE_SHA:&str="dd4513a7bcb71bc61aaf40d90873c83d9a1807e2bcc92680d6d5515616a535b3";
type V=M<u16,i64>;
type G=M<(u16,u8),i64>;
type Pa=M<(u16,u8,u8),i64>;
type Glued=M<(u16,u16,u8),i64>;
fn rem(x:i64)->i64{x.rem_euclid(P)}
fn mul(a:i64,b:i64)->i64{rem(rem(a)*rem(b))}
fn inv(a:i64)->i64{assert_ne!(rem(a),0);let(mut a,mut b,mut e)=(rem(a),1,P-2);while e>0{if e&1!=0{b=mul(a,b)}a=mul(a,a);e>>=1;}b}
fn sign(a:u32)->i64{if a%2==0{1}else{-1}}
fn add<K:Ord+Copy>(z:&mut M<K,i64>,k:K,x:i64){let t=rem(z.get(&k).copied().unwrap_or(0)+rem(x));if t==0{z.remove(&k);}else{z.insert(k,t);}}
fn hs(x:&[u8])->String{format!("{:x}",Sha256::digest(x))}
fn pin(f:&str,s:&str)->Vec<u8>{let b=fs::read(f).unwrap();assert_eq!(hs(&b),s,"{f}");b}
fn gunzip<T:serde::de::DeserializeOwned>(f:&str,s:&str)->T{pin(f,s);let b=Command::new("gzip").args(["-dc","--",f]).output().unwrap();assert!(b.status.success());serde_json::from_slice(&b.stdout).unwrap()}
fn mask_labels(m:u16)->Vec<usize>{(0..16).filter(|&i|m&(1<<i)!=0).collect()}
fn vec_cols(mate:bool)->Vec<V>{
 let mut w=vec![];let mut d=vec![];for i in 0..4{let(a,b)=(1<<(2*i+1),1<<(2*i+2));w.push([(a,1),(b,1)].into());d.push([(a,inv(2)),(b,rem(-inv(2)))].into());}
 let r=if mate{-RT}else{RT};
 w.push([(1,1),(512,inv(2*r))].into());d.push([(1,inv(2)),(512,rem(-inv(4*r)))].into());w.extend(d);w
}
fn exterior(w:&[V],m:u16)->V{
 let mut o:V=[(0,1)].into();
 for i in mask_labels(m){let mut b=V::new();for (&x,&p) in &o{for (&y,&z) in &w[i] {if x&y==0{add(&mut b,x|y,p*z*sign((u32::from(x)>>(y.trailing_zeros()+1)).count_ones()));}}}o=b;}
 o
}
fn exterior_det(w:&[V],m:u16)->V{
 let a=mask_labels(m);assert_eq!(a.len(),3);let mut d=V::new();
 for i in 0..8{for j in i+1..9{for k in j+1..10{
  let r=[1<<i,1<<j,1<<k];let at=|x:usize,y:usize|w[a[y]].get(&r[x]).copied().unwrap_or(0);
  let p=|i,j,k|mul(mul(at(0,i),at(1,j)),at(2,k));
  add(&mut d,r[0]|r[1]|r[2],p(0,1,2)+p(1,2,0)+p(2,0,1)-p(2,1,0)-p(0,2,1)-p(1,0,2));
 }}}
 d
}
fn parity_project(s:i64,b:i64)->i64{mul(s-b,inv(2))}
fn left_cre(i:u8,z:&M<u16,i64>)->M<u16,i64>{
 let mut o=M::new();let bit=1<<i;for (&k,&x) in z{if k&bit==0{add(&mut o,k|bit,x*sign((k&(bit-1)).count_ones()));}}o
}
fn left_dual(i:u8,z:&M<u16,i64>)->M<u16,i64>{
 let mut o=M::new();let bit=1<<i;for (&k,&x) in z{if k&bit!=0{add(&mut o,k^bit,x*sign((k&(bit-1)).count_ones()));}}o
}
fn explicit_carbasis(m:u16,a:u8,source:u8)->V{
 let mut o=left_dual(a,&[(1<<source,1)].into());for &i in mask_labels(m).iter().rev(){o=left_cre(i as u8,&o);}
 o
}
fn synthetic()->Value{
 // Distinct left/right leg support, dual inside the mask and an outside label; no anti-normal reordering.
 let m=0x1273u16;assert_eq!(m.count_ones(),7);let mut n=0;
 for a in 0..16 {for s in 0..16 {assert_eq!(explicit_carbasis(m,a,s),if a==s{[(m,1)].into()}else{V::new()});n+=1;}}
 let right=explicit_carbasis(m,0,0);
 let mut wrong=V::from([(1,1)]);
 for &j in mask_labels(m).iter().rev(){wrong=left_cre(j as u8,&wrong);}
 wrong=left_dual(0,&wrong);
 assert_eq!(right,V::from([(m,1)]));assert!(wrong.is_empty());
 // The two-term cross cancellation when commuting B across a creator is mandatory.
 let u=V::from([(1,1),(4,3)]);let mut x=left_dual(0,&left_cre(0,&u));for (m,v) in left_cre(0,&left_dual(0,&u)){add(&mut x,m,v);}assert_eq!(x,u);
 for (p,sig) in [(9,1),(27,-1),(0,1)]{
  let sb=p*sig;let mate=-sb;let half=mul(p+mate,inv(2));let anti=mul(p-mate,inv(2));let half_s=mul(sb-p,inv(2));let anti_s=mul(sb+p,inv(2));
  assert_eq!(parity_project(half,half_s),if sig==-1{p}else{0});assert_eq!(parity_project(anti,anti_s),0);
 }
 // Flipping each of eight odd native letters is positive overall; dropping dual gives minus.
 assert_eq!(sign(8),1);assert_eq!(sign(7),-1);
 json!({"car_dual_contract_checks":n,"cross_checked":true,"wrong_operator_order_rejected":true,"odd_half_trace_checked":true,"odd_double_factor_rejected":mul(27,inv(2))!=27})
}
fn main(){
 assert_eq!(std::env::args().count(),1,"archive/synthetic qualification only");
 assert_eq!(rem(C+RT),0);assert_eq!(mul(C,C),P-1);
 pin("retained-engine.rs",RAW_ENGINE_SHA);
 let invtab=fs::read_to_string("raw7-inventory.tsv").unwrap();let mut audit=vec![];let mut mask_domain=S::new();let mut raw0=vec![];
 for row in invtab.lines().skip(1){
  let a:Vec<_>=row.split('\t').collect();assert_eq!(a.len(),8);assert_eq!(a[5],"11440");
  let id=a[0].parse::<usize>().unwrap();assert_eq!(id,audit.len());let b:Vec<(u16,u8,i64)>=gunzip(a[7],a[6]);assert!(b.windows(2).all(|v|(v[0].0,v[0].1)<(v[1].0,v[1].1)));
  assert!(b.iter().all(|&(m,_,x)|m.count_ones()==7&&x>0&&x<P));if id==0{raw0=b.clone();}
  let bank_meta=a[7].strip_suffix(".gz").unwrap();let meta:Value=serde_json::from_slice(&fs::read(bank_meta).unwrap()).unwrap();assert!(meta["raw"]==a[6]&&meta["words"]==11440&&meta["keys"]==b.len()&&meta["seed_visits"]==0);
  let site:Vec<u32>=a[1..5].iter().map(|x|x.parse().unwrap()).collect();assert_eq!(meta["site"],json!(site));
  let masks=b.iter().map(|x|x.0).collect::<S<_>>();mask_domain.extend(masks.iter().copied());
  audit.push(json!({"index":id,"site":site,"bank":a[7],"digest":a[6],"metadata_sha":hs(&fs::read(bank_meta).unwrap()),"completion":11440,"nonzero_coordinates":b.len(),"stored_nonzero_masks":masks.len()}));
 }
 assert_eq!(audit.len(),14);let all=(0..=u16::MAX).filter(|x|x.count_ones()==7).collect::<S<_>>();assert_eq!(all.len(),11440);
 let known=raw0[0].0;let zero=*all.iter().find(|&&m|!raw0.iter().any(|x|x.0==m)).unwrap();
 let actual=|m|raw::word([3,192,24,65535],u32::from(m),&mut raw::Meter::new(),&mut HashMap::new(),&mut 0);
 let expected:M<u32,i64>=raw0.iter().filter(|x|x.0==known).map(|x|(u32::from(x.1),x.2)).collect();
 assert!(!expected.is_empty()&&actual(known)==expected&&actual(zero).is_empty());
 let b=pin("compact-word.out",PACK_SHA);let header="matched native scale common factor: -64*8192/(84*1811939328*16384); columns: native creator-mask, split parent-3form mask, native dual annihilator one-mask, signed numerator";
 let s=std::str::from_utf8(&b).unwrap();assert_eq!(s.lines().next().unwrap(),header);
 let mut seen=S::new();let mut packet=vec![];
 for ln in s.lines().skip(1){let x=ln.split_ascii_whitespace().map(|v|v.parse::<i64>().unwrap()).collect::<Vec<_>>();assert_eq!(x.len(),4);
  let m=u16::try_from(x[0]).unwrap();let w=u16::try_from(x[1]).unwrap();let a=u16::try_from(x[2]).unwrap();assert!(m.count_ones()==7&&w<1024&&w.count_ones()==3&&a.count_ones()==1);
  let j=a.trailing_zeros() as u8;assert!(seen.insert((m,w,j)));packet.push((m,w,j,x[3]));}
 assert_eq!(packet.len(),56212);let need=seen.iter().map(|x|x.0).collect::<S<_>>();assert!(need.is_subset(&all));
 let mut pas=M::<u16,Pa>::new();let mut inv_index=M::<(u16,u8),G>::new();
 let rawparent:Vec<(u16,u16,u8,u8,i64)>=gunzip("oldmap-120.json.gz",PARENT_SHA);
 for (w,g,j,t,x) in rawparent{assert!(w<1024&&w.count_ones()==3&&g<1024&&g.count_ones()==2&&j<16&&t<16&&x>0&&x<P);
  assert!(pas.entry(w).or_default().insert((g,j,t),x).is_none());assert!(inv_index.entry((w,j)).or_default().insert((g,t),x).is_none());}
 assert_eq!(pas.len(),120);let scale=mul(N,inv(D));assert_ne!(scale,0);
 let (w,wm)=(vec_cols(false),vec_cols(true));let mut ext=M::new();
 for x in (0..1024u16).filter(|m|m.count_ones()==3){
  let a=exterior(&w,x);assert_eq!(a,exterior_det(&w,x));let mut reflect=V::new();
  for (&k,&z) in &a{add(&mut reflect,k,if k&512==0{z}else{-z});}
  assert_eq!(reflect,exterior(&wm,x));ext.insert(x,a);
 }
 let synth=synthetic();
 let mut gl1=Glued::new();let mut gl2=Glued::new();let mut n1=0;
 // Independently scheduled joins, preserving both vector-leg wedge orientation and creator/dual ordering.
 for &(m,w,j,x) in &packet {
  let v=mul(x,scale);
  for (&b,&y) in &ext[&w]{if let Some(g)=inv_index.get(&(b,j)){for (&(g,t),&z) in g{add(&mut gl1,(m,g,t),mul(mul(v,y),z));n1+=1;}}}
 }
 let mut coeff=M::<(u16,u8,u16),i64>::new();
 for &(m,w,j,x) in &packet{for (&v,&y) in &ext[&w]{add(&mut coeff,(v,j,m),mul(x,y));}}
 for ((v,j,m),x) in coeff {for (&(g,t,u),&y) in &pas[&v]{if t==j{add(&mut gl2,(m,g,u),mul(mul(x,y),scale));}}}
 assert_eq!(gl1,gl2);assert!(!gl1.is_empty());let gl=serde_json::to_vec(&gl1.into_iter().map(|((m,g,t),x)|[m as i64,g as i64,t as i64,x]).collect::<Vec<_>>()).unwrap();
 // Abstract joined coordinates are intentionally kept separate from physical K/I, no v1 archive response generated.
 fs::write("abstract-dual-contraction.json",&gl).unwrap();
 let report=json!({"scope":"Physical raw archive format + two archived known words replayed, abstract v1 CAR gluing only; no v1 site response, Ward or terminal.",
 "source":{"packet_sha":PACK_SHA,"rows":packet.len(),"scale_num":N,"scale_den":D,"reference_factor_mod":scale,"root_rt":RT,"native_root_c":C,"external_ell":"excluded; +1/4 at physical normalization","negative_center":"(A-cB)/2; not applied to abstract parent map"},
 "orientation":"ascending native creator product written left to right; rightmost normalized dual contracts the degree-one parent first; transpose raw7 prefix then last; split parent legs ordered X1..X5,Y1..Y5",
 "required_packet_masks":need.len(),"canonical_raw_masks":all.len(),"known_control":{"site":[3,192,24,65535],"positive_mask":known,"positive_values":expected,"covered_zero_mask":zero},
 "tests":synth,"archives":audit,"abstract_glue":{"parent_sha":PARENT_SHA,"basis_arguments":pas.len(),"ordered_emissions":n1,"logical":hs(&gl),"coordinates":serde_json::from_slice::<Vec<[i64;4]>>(&gl).unwrap().len(),"schema":["native_C_mask","abstract_geometric_two_leg_mask","abstract_geometric_spin16","residue"]},
 "physical_blocker":"Missing pinned map from contracted selected geometric 560 parent (ordered vector legs, spin16) to literal compact native coefficient rows, or an exact ordered Ward reconstruction including mixed commutators from native old120. The oldmap-120 abstract map is not itself a native K/I parent."});
 let b=serde_json::to_vec_pretty(&report).unwrap();fs::write("raw7-compatibility.json",&b).unwrap();println!("{} {}",hs(&b),report["abstract_glue"]);
}
