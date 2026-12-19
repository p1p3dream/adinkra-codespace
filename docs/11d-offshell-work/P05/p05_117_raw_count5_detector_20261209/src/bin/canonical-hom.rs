use serde_json::{json,Value};
use sha2::{Digest,Sha256};
use std::collections::BTreeMap as M;
type V=M<u8,i128>;
fn hash(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn read(p:&str,s:&str)->Value{let a=std::fs::read(p).unwrap();assert_eq!(hash(&a),s);serde_json::from_slice(&a).unwrap()}
fn sgn(n:u32)->i128{if n&1==0{1}else{-1}}
fn charge(i:usize,u:u8)->(u8,i128) {
 let j=i.min(15-i);let b=1<<j;
 let x=if i<8{if u&b!=0{2*sgn((i&5).count_ones())}else{0}}else if u&b==0{1}else{0};
 (u^b,x*sgn((u&(b-1)).count_ones()))
}
fn label(i:usize,k:usize)->i64{1-2*((i>>(3-k))&1)as i64}
fn spin(op:&[(usize,usize,i64)],u:u8)->V {
 let mut v=V::new();
 for &(j,i,z) in op {
  // Antisymmetrized form, exactly 4 times standard dSpin.
  let (a,x)=charge(15-i,u);let (b,y)=charge(j,a);
  let (c,q)=charge(j,u);let (d,h)=charge(15-i,c);
  assert_eq!(b,d);
  let z=z as i128*sgn((i&5).count_ones())*(x*y-q*h);
  assert_eq!(z%2,0);*v.entry(b).or_insert(0)+=z/2;
 }
 v.retain(|_,x|*x!=0);v
}
fn root(k:usize,up:bool)->Vec<(usize,usize,i64)>{
 let delta=|r|if r==k{2}else if k<3&&r==k+1{-2}else{0};
 (0..16).flat_map(|i|(0..16).map(move|j|(j,i))).filter(|&(j,i)|(0..4).all(|r|label(j,r)-label(i,r)==delta(r))).map(|(j,i)|if up{(j,i,1)}else{(i,j,1)}).collect()
}
fn apply(rs:&[V],v:&V)->V{let mut o=V::new();for (&u,x)in v{for (&w,y)in&rs[u as usize]{*o.entry(w).or_insert(0)+=x*y;}}o.retain(|_,x|*x!=0);o}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert_eq!(a.len(),3);
 let atlas84=read(&a[1],"5787905a38873c378f822962f46b5aa1ac51a54e417b30d0505585ce2062cd1f");
 let atlas44=read(&a[2],"d2c4dd41235c51bf41477e474274868c885a4226f5b7962884f63d2b2874e99c");
 let mut controls=vec![];let mut exact=0;
 for (atlas,tag,hi,tau) in [(&atlas84,"181545",192,[2,2,2,0]),(&atlas44,"91960",0,[4,0,0,0])]{
  let bs=atlas["branches"].as_array().unwrap();
  let mut branches:Vec<[i64;5]>=bs.iter().map(|b|{
   assert!(b["highest"].as_array().is_some_and(|v|!v.is_empty()));
   assert!(b["lowering_words"].as_array().is_some_and(|v|!v.is_empty()));
   assert!(!b["pbw_pivots"].is_null() && !b["pbw_visited"].is_null());
   serde_json::from_value(b["doubled_highest_weight"].clone()).unwrap()
  }).collect();
  branches.sort_unstable();branches.dedup();assert_eq!(bs.len(),branches.len());
  let mut target=vec![];
  for i in 0..=10{for j in 0..=i{for k in 0..=j{for l in 0..=k{
   // Last coordinate is exactly zero because tau4 = 0.
   let w=[i,j,k,l,0];
   if (0..4).all(|a|w[a]>=tau[a]&&tau[a]>=w[a+1])&&w.iter().all(|x|x%2==0){target.push(w);}
  }}}}
  assert_eq!(target,branches);
  for k in 0..4 {assert!(spin(&root(k,true),hi).is_empty());}
  controls.push(json!({"representation":tag,"left_highest":hi,"compact_highest_doubled":tau,"admissible_d5_weights_doubled":branches,"all_marked_PBW_projections_present":true}));
 }
 let g=|i:usize,w:u8|{let (q,c)=charge(i,w);if c==0{V::new()}else{V::from([(q,c)])}};
 for k in 0..4{for up in [false,true]{
  let r=root(k,up);
  let s:Vec<_>=(0..=255).map(|u|spin(&r,u)).collect();
  for i in 0..16{for j in 0..16{
   let h=|a:usize,b:usize|if a+b==15{sgn((a&5).count_ones())}else{0};
   assert_eq!(r.iter().map(|&(n,m,x)|x as i128*(i128::from(m==i)*h(n,j)+i128::from(m==j)*h(i,n))).sum::<i128>(),0);
  }}
  for u in 0..=255u8{for i in 0..16{
   let mut t=apply(&s,&g(i,u));
   for (q,c) in &s[u as usize]{for (w,x) in g(i,*q){*t.entry(w).or_insert(0)-=c*x;}}
   t.retain(|_,x|*x!=0);
   let mut want=V::new();for &(n,m,c) in &r{if m==i{for (w,x)in g(n,u){*want.entry(w).or_insert(0)+=4*x*c as i128;}}}
   assert_eq!(t,want);exact+=1;
  }}
 }}
 println!("{}",json!({"schema":"p05-canonical-odd-Clifford-exact-Hom-qualification-v1","cutoff_reason":"Lambda^j of a half-spin has eight weights of each first-coordinate sign; 560 sits in Lambda^2 V tensor half-spin, so doubled first coordinate <= min(j,16-j)+3 <= 10 on odd j","grade_sheets_independent":true,"targets":controls,"exact_compact_Clifford_commutators":exact,"exact_compact_metric_equations":2048,"scope":"D5 evaluation image over Q(c); no exact modular-kernel lift, no deck cancellation or physical regularity asserted","physical_reads":0}));
}
