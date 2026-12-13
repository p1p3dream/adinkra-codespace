use num_bigint::BigInt;
use num_rational::BigRational as Q;
use serde_json::{Value,json};
use sha2::{Digest,Sha256};
use std::{collections::BTreeMap as M,fs,process::Command};
const FIELD:&str="a5439eb4db3f0d3ad3352a176b48f19920b171c26a2b06f03863b4ba320c9cdd";
const EQUATION:&str="8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796";
const GAMMA:&str="330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b";
type K=(i32,u8,u8,u16);
type G=[Q;2];
fn qi(i:i32)->Q{Q::from_integer(i.into())}
fn q0()->Q{qi(0)}
fn sg(n:u32)->i32{if n%2==0{1}else{-1}}
fn h(i:usize)->i32{sg((i&5).count_ones())}
fn ser(v:&Q)->[String;2]{[v.numer().to_string(),v.denom().to_string()]}
fn ga(v:&G)->[[String;2];2]{[ser(&v[0]),ser(&v[1])]}
fn phase(v:&Q,k:i32)->G{match k.rem_euclid(4){0=>[v.clone(),q0()],1=>[q0(),v.clone()],2=>[-v,q0()],_=>[q0(),-v]}}
fn add(x:&mut G,y:G,q:i32){for i in 0..2{x[i]+=&y[i]*qi(q);}}
fn on(g:i32,t:u8,(_,r,u,m):K)->i32{2*i32::from(r)-g+(t.count_ones()+u.count_ones()) as i32-m.count_ones() as i32}
fn read(p:&str,pin:&str,g:i32)->M<K,Q>{
 let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),pin);
 let z=Command::new("gzip").args(["-dc",p]).output().unwrap();assert!(z.status.success());let j:Value=serde_json::from_slice(&z.stdout).unwrap();
 let mut v=M::new();for t in j["entries"].as_array().unwrap(){
  let o=t[0].as_i64().unwrap()as i32;let r=t[1].as_u64().unwrap()as u8;let u=t[2].as_u64().unwrap()as u8;
  let m=t[3].as_array().unwrap().iter().map(|i|1u16<<i.as_u64().unwrap()).sum::<u16>();
  assert_eq!(u8::try_from(g&1).unwrap() as u32,(u.count_ones()+m.count_ones())%2);
  assert_eq!(2*o,i32::from(r)+11-m.count_ones()as i32);
  let x=Q::new(t[4].to_string().parse::<BigInt>().unwrap(),t[5].to_string().parse::<BigInt>().unwrap());
  assert_ne!(x,q0());assert!(v.insert((o,r,u,m),x).is_none());
 }v
}
// Independent inverse selection of the three raw differential families.
// p -> -p changes Clifford contractions, not derivative creators.
fn prec((o,r,u,m):K,minus:bool)->Vec<(K,i32,&'static str)>{
 let mut out=vec![];for j in [7,0]{let a=1<<j;
  if u&a!=0{out.push(((o,r,u^a,m),sg((u&(a-1)).count_ones()),"active-derivative"));}
 }
 if r>0{for j in [0usize,7]{
  let a=1u16<<j;if m&a!=0{out.push(((o,r-1,u,m^a),sg(u.count_ones()+(m&(a-1)).count_ones()),"radical-derivative"));}
  let j0=15-j;let b=1u16<<j0;
  if m&b==0 {
   let q=sg(u.count_ones()+(m&(b-1)).count_ones())*h(j)*if minus{1}else{-1};
   out.push(((o-1,r-1,u,m^b),q,"normal-contraction"));
  }
 }}
 out
}
fn l(i:usize,u:u8,minus:bool)->Option<(u8,i32)>{
 let b=1u8<<i.min(15-i);
 if (u&b!=0)!=(i<8){return None}
 let c=if i<8{2*h(i)*if minus{-1}else{1}}else{1};
 Some((u^b,c*sg((u&(b-1)).count_ones())))
}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert!((3..=4).contains(&a.len()));
 let mut gamma_nonzero=0;
 if a.len()==4{
  let b=fs::read(&a[3]).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),GAMMA);assert_eq!(&b[..8],b"SQPGATE1");
  for k in 0..11{for i in 0..32{for j in 0..32{
   let n=72+2*(k*1024+(31-i)*32+j);
   let x=i32::from(i16::from_le_bytes([b[n],b[n+1]]))*sg((i as u32&21).count_ones());
   let t=|i|if i<16{-1}else{1};
   let expected=if k==1||k==6{-1}else{1};
   assert_eq!(-t(i)*t(j)*x,expected*x);
   gamma_nonzero+=usize::from(x!=0);
  }}}
  assert!(gamma_nonzero>100);
 }
 let f=read(&a[1],FIELD,3);let e=read(&a[2],EQUATION,4);
 // Select one literal row by locality: all three incoming families
 // contribute nonzero exact values. Selection never changes the data.
 let (key,val)=e.iter().find(|(k,_)|k.0==0&&k.1==1&&{
  let mut sums=[q0(),q0(),q0()];
  for (x,c,z)in prec(**k,false){if let Some(q)=f.get(&x){sums[if z=="active-derivative"{0}else if z=="radical-derivative"{1}else{2}]+=q*qi(c);}}
  sums.iter().all(|q|*q!=q0())
 }).unwrap();let key=*key;
 let mut plus=q0();let mut opposite=[q0(),q0()];let mut wrong=[q0(),q0()];let mut terms=vec![];
 for ((k,c,kind),(kk,cc,typ))in prec(key,false).into_iter().zip(prec(key,true)){
  assert_eq!(k,kk);assert_eq!(kind,typ);
  let Some(x)=f.get(&k)else{continue};
  plus+=x*qi(c);let y=phase(x,on(3,0,k));add(&mut opposite,y.clone(),cc);add(&mut wrong,y.clone(),c);
  terms.push(json!({"source_key":k,"kind":kind,"plus_source":ser(x),"minus_source":ga(&y),"plus_op":c,"minus_op":cc}));
 }
 assert_eq!(&plus,val);
 let want=phase(val,on(4,0,key));assert_eq!(opposite,want);assert_ne!(wrong,want);
 let mut checks=0;
 for t in 0..=255u8{for i in 0..16{match (l(i,t,false),l(i,t,true)){
  (None,None)=>(),
  (Some((u,p)),Some((v,m)))=>{assert_eq!(u,v);
   assert_eq!(phase(&qi(m),t.count_ones()as i32),phase(&qi(p),u.count_ones()as i32-1));
  }
  _=>panic!(),
 }checks+=1;}}
 // Literal active opposite Ward generator control on one selected
 // field and one selected equation coordinate, with a nonzero t row.
 let mut reads=vec![];let sk=terms[0]["source_key"].clone();let x:K=serde_json::from_value(sk).unwrap();
 for (g,k,z)in [(3,x,&f[&x]),(4,key,val)]{
  let (out,p)=l(15,0,false).unwrap();let (mout,n)=l(15,0,true).unwrap();assert_eq!(out,mout);
  let lhs=phase(&(z*qi(n)),on(g,0,k));
  let rhs=phase(&(z*qi(p)),on(g,out,k)-1);
  assert_eq!(lhs,rhs);
  let (vac,pg)=l(0,out,false).unwrap();let(mvac,mg)=l(0,out,true).unwrap();
  assert_eq!(vac,0);assert_eq!(mvac,0);
  let lhs2=phase(&(z*qi(p*mg)),on(g,out,k));
  let rhs2=phase(&(z*qi(p*pg)),on(g,vac,k)-1);assert_eq!(lhs2,rhs2);
  reads.push(json!({"ghost":g,"source_key":k,"selected_plus_value":ser(z),"minus_value":ga(&phase(z,on(g,0,k))),"left_create_output":out,"left_plus_annihilator":pg,"left_minus_annihilator":mg,"minus_creator_conjugacy_value":ga(&lhs),"minus_annihilator_conjugacy_value":ga(&lhs2)}));
 }
 let mut out=json!({"schema":"p05-actual-selected-opposite-frame-local-control-v1","canonical_i_convention":"g=iT, inverse active label -i and radical +i, coordinate phase i^(2r-ghost+popcount(left)+popcount(right)-popcount(dual))","field_sha":FIELD,"equation_sha":EQUATION,"field_support":f.len(),"equation_support":e.len(),"opposite_active_literal_label_checks":checks,"whole_archive_parity_and_Laurent_labels":f.len()+e.len(),"actual_euler_trial":{"key":key,"signed_inputs":terms,"plus_equation":ser(val),"minus_equation":ga(&opposite),"wrong_no_normal_sign_flip":ga(&wrong)},"actual_left_charge_covariance":reads,"scope":"actual selected generic generator transport in fixed signed charts at the archived gravitational point; not cyclic trace, pairing, or integral two-sided saturation test","physical_new_reads":0});
 if a.len()==4{out["schema"]=json!("p05-actual-selected-opposite-frame-local-control-v2");out["gamma_lift"]=json!({"gamma_sha":GAMMA,"tested_bilinear_entries":11*32*32,"nonzero":gamma_nonzero,"longitudinal_flipped":[1,6],"transverse_fixed":[0,2,3,4,5,7,8,9,10]});}
 println!("{out}");
}
