use std::{collections::BTreeSet,fs,path::Path};
use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use num_integer::Integer;
use serde_json::{Value,json};
use sha2::{Digest,Sha256};
const H:&str="7083b2776fe41a554eb3b1bde6ba32995d770ff683aa22a2cd3fe7b173729c48";
fn read(p:&Path)->(Value,String){
 let x=fs::read(p).unwrap();let h=format!("{:x}",Sha256::digest(&x));
 (serde_json::from_slice(&x).unwrap(),h)
}
fn v(x:&Value)->usize{x.as_u64().unwrap()as usize}
fn verify_link(src:&Path,dst:&Path){
 match fs::hard_link(src,dst){
  Ok(())=>{},Err(e) if e.kind()==std::io::ErrorKind::AlreadyExists=>{
   assert_eq!(fs::read(src).unwrap(),fs::read(dst).unwrap(),"conflicting immutable admission");
  },Err(e)=>panic!("{e}"),
 }
}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert_eq!(a.len(),7);
 let src=Path::new(&a[1]);let id=a[2].parse::<usize>().unwrap();let rt=a[3].parse::<usize>().unwrap();
 let nh=a[4].parse::<usize>().unwrap();let expected=&a[5];let dst=Path::new(&a[6]);
 let (m,mh)=read(&src.join("acceptance.json"));assert_eq!(&mh,expected);
 assert_eq!((v(&m["node"]),v(&m["rt"]),v(&m["normal"])),(id,rt,nh));
 assert!(v(&m["max_cpu_live_leaf"])<5_000_000&&v(&m["max_cpu_moves_leaf"])<80_000_000);
 let (p,ph)=read(&src.join("plan.json"));assert_eq!(fs::read(src.join("local-plan.json")).unwrap(),fs::read(src.join("plan.json")).unwrap());
 let (f,fh)=read(&src.join("sparse-finish.json"));assert_eq!(f["node"],id);assert_eq!(f["rt"],rt);assert_eq!(f["q"],p["q"]);assert_eq!(f["gpu_only_detector_cut"],true);
 let (audit,ah)=read(&src.join("gpu-detector-audit.json"));
 for k in ["candidate_keys","cpu_reference_moves","cpu_reference_peak","method","nonzero_keys"]{assert_eq!(audit[k],f["cpu_control"][k]);}
 let files=m["files"].as_object().unwrap();let plan=p["leaves"].as_array().unwrap();
 assert_eq!(files.len(),plan.len());assert_eq!(files.len(),v(&m["leaves"]));assert_eq!(files.len(),v(&f["receipts"]));
 let mut seen=BTreeSet::new();let mut sum=Q::from_integer(0.into());
 for slot in plan{
  let x=slot.as_array().unwrap().iter().map(v).collect::<Vec<_>>();assert_eq!(x.len(),7);
  assert_eq!(x[3],rt);assert!(x[0]<4); // Mask scope comes from the identical independently generated plan.
  let n=format!("n{}-k{}-h{}-r{}-i{}-j{}.json",x[0],x[1],x[2],x[4],x[5],x[6]);assert!(seen.insert(n.clone()));
  let (leaf,digest)=read(&src.join(&n));assert_eq!(digest,files[&n]);assert_eq!(leaf["node"],id);assert_eq!(leaf["q"],p["q"]);assert_eq!(leaf["normal_slot"],*slot);
  let numerator=leaf["num"].as_str().unwrap().parse::<Z>().unwrap();let d=leaf["den"].as_str().unwrap().parse::<Z>().unwrap();
  assert!(d>Z::from(0));assert_eq!(numerator.gcd(&d),Z::from(1));sum+=Q::new(numerator,d);
 }
 assert_eq!(sum.to_string(),m["subtotal"].as_str().unwrap());
 // All files and the shard subtotal passed before writing anything into global join scope.
 fs::create_dir_all(dst).unwrap();
 verify_link(&src.join("plan.json"),&dst.join(format!("plan-{H}.json")));
 for x in &seen{verify_link(&src.join(x),&dst.join(x));}
 verify_link(&src.join("acceptance.json"),&dst.join("gpu-acceptance.json"));
 verify_link(&src.join("gpu-detector-audit.json"),&dst.join("gpu-detector-audit.json"));
 verify_link(&src.join("sparse-finish.json"),&dst.join(format!("sparse-finish-{H}.json")));
 println!("{}",json!({"node":id,"rt":rt,"receipt_count":seen.len(),"subtotal":sum.to_string(),"acceptance_sha":mh,"plan_sha":ph,"finish_sha":fh,"detector_audit_sha":ah,"scope":"only immutable leaves and exact seedless plan"}));
}
