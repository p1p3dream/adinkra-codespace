use std::{collections::BTreeMap as M,fs,process::Command};
use serde_json::json;
use sha2::{Sha256,Digest};
const Q:i64=65521;
type K=(u16,u8);
type Row=M<K,i64>;
fn hash(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn inv(x:i64)->i64{let(mut a,mut y,mut e)=(x,1,Q-2);while e>0{if e&1!=0{y=y*a%Q}a=a*a%Q;e>>=1;}y}
fn add(x:&mut Row,k:K,v:i64){let t=(x.get(&k).copied().unwrap_or(0)+v).rem_euclid(Q);if t==0{x.remove(&k);}else{x.insert(k,t);}}
fn eliminate(mut a:Row,b:&M<K,Row>)->Row {while let Some((&k,&v))=a.first_key_value(){let Some(p)=b.get(&k)else{break;};for (&j,&w) in p{add(&mut a,j,-w*v)}}a}
fn append(a:Row,p:&mut M<K,Row>)->bool{let mut a=eliminate(a,p);let Some((&k,&v))=a.first_key_value()else{return false;};let d=inv(v);for x in a.values_mut(){*x=*x*d%Q;}assert!(p.insert(k,a).is_none());true}
fn main(){
 let g=fs::read("abstract-dual-contraction.json").unwrap();assert_eq!(hash(&g),"e1dc5baad290b3bd2870f128a653e498d167295b2b65741dd92cf3edd3ba3876");
 let a=fs::read("oldmap-120.json.gz").unwrap();assert_eq!(hash(&a),"b1a95d28c270ed53b24aab91c130108695a2582c1e13a401c55454a153469aaf");
 let z=Command::new("gzip").args(["-dc","oldmap-120.json.gz"]).output().unwrap();assert!(z.status.success());
 let parent:Vec<(u16,u16,u8,u8,i64)>=serde_json::from_slice(&z.stdout).unwrap();
 let mut pa=M::<(u16,u8),Row>::new();for(w,g,j,t,x) in parent{assert!(pa.entry((w,j)).or_default().insert((g,t),x).is_none());}
 let joined:Vec<(u16,u16,u8,i64)>=serde_json::from_slice(&g).unwrap();
 let mut gl=M::<u16,Row>::new();for(m,g,t,x) in joined{assert!(gl.entry(m).or_default().insert((g,t),x).is_none())}
 let mut p=M::new();let mut anchors=vec![];for (id,r) in &pa{if append(r.clone(),&mut p){anchors.push(id);}}
 let mut h=M::new();for r in gl.values(){assert!(eliminate(r.clone(),&p).is_empty());append(r.clone(),&mut h);}
 assert_eq!(p.len(),560);
 let out=json!({"prime":Q,"scope":"Abstract row-space proof only; native anchor values not provided or evaluated","available_abstract_parent_arguments":pa.len(),"independent_parent_span":p.len(),"v1_native_creator_masks_after_abstract_glue":gl.len(),"v1_contracted_geometry_span":h.len(),"all_v1_rows_in_old_parent_span":true,"parent_pivot_arguments_native_threeform_mask_and_dual":anchors,"physical_anchor_to_extract":"For each listed (W,j), B_j applied to the actual negative-center selected old120(W) at the reference norm, expressed as ordered compact Ward operators over the degree-zero projector, with commutators.",
 "native_parent":"Not supplied. This plan identifies enough anchors and the target span; it is not a coordinate map into physical coefficient rows."});
 let b=serde_json::to_vec_pretty(&out).unwrap();fs::write("section-plan.json",&b).unwrap();println!("{} nspan {} v1span {}",hash(&b),p.len(),h.len());
}
