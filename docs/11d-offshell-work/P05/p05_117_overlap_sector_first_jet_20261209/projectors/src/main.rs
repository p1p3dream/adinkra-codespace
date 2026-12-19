use std::{fs,collections::BTreeMap};
use num_bigint::BigInt;
use num_rational::BigRational as Q;
use sha2::{Sha256,Digest};
use serde_json::{Value,json};
type M=BTreeMap<(usize,usize),Q>;
type V=Vec<(usize,Q)>;
fn q(x:i64)->Q{Q::from_integer(BigInt::from(x))}
fn dec(x:&Value)->V{x.as_array().unwrap().iter().map(|a|(a[0].as_u64().unwrap() as usize,Q::new(a[1][0].as_str().unwrap().parse().unwrap(),a[1][1].as_str().unwrap().parse().unwrap()))).collect()}
fn clean(m:&mut M){m.retain(|_,v|v!=&q(0));}
fn mul(a:&M,b:&M)->M{let mut z=M::new();for (&(i,j),v) in a{for (&(k,l),w) in b.range((j,0)..=(j,255)){assert_eq!(k,j);*z.entry((i,l)).or_default()+=v*w;}}clean(&mut z);z}
fn dot(a:&V,b:&V)->Q{a.iter().flat_map(|(i,v)|b.iter().filter(move|(j,_)|i==j).map(move|(_,w)|v*w)).sum()}
fn main(){
 let mut argv=std::env::args().skip(1);let b=fs::read(argv.next().unwrap()).unwrap();let dst=argv.next().unwrap();
 let hash=format!("{:x}",Sha256::digest(&b));assert_eq!(hash,"0f6d44b813af3732d85f8192c930a841551656a45b91cd51d738ba1c023425f9");
 let j:Value=serde_json::from_slice(&b).unwrap();assert_eq!(j["left_highest"],json!([[44,0],[84,192]]));
 let rr:Vec<_>=j["rows"].as_array().unwrap().iter().map(|x|(x["dimension"].as_u64().unwrap(),dec(&x["left_vector"]),dec(&x["left_dual"]))).collect();
 let mut m=vec![M::new(),M::new()];
 for (a,(d,v,f)) in rr.iter().enumerate(){
  for (b,(_,w,_)) in rr.iter().enumerate(){assert_eq!(dot(f,w),q(i64::from(a==b)));}
  let x=match d{44=>0,84=>1,_=>panic!()};
  for (i,u) in v{for (j,w) in f{assert!(i.count_ones()%2==0&&j.count_ones()%2==0);*m[x].entry((*i,*j)).or_default()+=u*w;}}
 }
 for x in &mut m{clean(x);}
 assert_eq!(rr.iter().filter(|x|x.0==44).count(),44);assert_eq!(rr.iter().filter(|x|x.0==84).count(),84);
 let split=|odd:bool|->M {(0usize..256).filter(|i|(i.count_ones()%2!=0)==odd).map(|i|((i,i),q(1))).collect()};
 let mut ev=m[0].clone();for (&k,v) in &m[1]{*ev.entry(k).or_default()+=v;}clean(&mut ev);assert_eq!(ev,split(false));
 m.push(split(true));
 let mut muta=m[0].clone();*muta.get_mut(&(0,0)).unwrap()=q(-1);assert_ne!(mul(&muta,&muta),muta);
 let mut mutb=m[1].clone();*mutb.entry((0,0)).or_default()+=q(1);assert!(!mul(&m[0],&mutb).is_empty());
 let mut out=vec![];
 for (i,&d) in [44,84,128].iter().enumerate(){
  for j in 0..3{assert_eq!(mul(&m[i],&m[j]),if i==j{m[i].clone()}else{M::new()});}
  let tr:Q=m[i].iter().filter(|((i,j),_)|i==j).map(|(_,v)|v.clone()).sum();assert_eq!(tr,q(d));
  let rr=m[i].iter().map(|(&(i,j),v)|json!([i,j,v.numer().to_string(),v.denom().to_string()])).collect::<Vec<_>>();
  println!("dimension {d}: exact trace {tr}, {} entries",rr.len());out.push(json!({"dimension":d,"trace":d,"entries":rr}));
 }
 fs::write(dst,serde_json::to_vec(&json!({"schema":"p05-marked-left-active-sector-projectors-v1","source_bridge_sha":hash,"matrix_orientation":"entries=[out,in,num,den]; Tr(P T)/dim uses P[in,out] T[out,in]","arity":256,"sectors":out,"controls":{"dual_pairs":rr.len()*rr.len(),"all_products":9,"split_parity":true,"wrong_pivot_sign_rejected":true,"wrong_sector_overlap_rejected":true}})).unwrap()).unwrap();
}
