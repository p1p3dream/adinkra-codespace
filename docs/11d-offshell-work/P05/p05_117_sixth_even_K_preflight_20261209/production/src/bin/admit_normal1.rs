use std::{fs,path::Path,collections::BTreeSet};
use serde_json::{Value,json};
use sha2::{Sha256,Digest};
use num_integer::Integer;
use num_bigint::BigInt;
const H:&str="7083b2776fe41a554eb3b1bde6ba32995d770ff683aa22a2cd3fe7b173729c48";
fn digest(x:&[u8])->String{format!("{:x}",Sha256::digest(x))}
fn v(a:&Value)->usize{a.as_u64().unwrap()as usize}
fn read(path:&Path)->(Value,String){let x=fs::read(path).unwrap();(serde_json::from_slice(&x).unwrap(),digest(&x))}
fn link(a:&Path,b:&Path){
 match fs::hard_link(a,b){Ok(())=>{},Err(e) if e.kind()==std::io::ErrorKind::AlreadyExists=>assert_eq!(fs::read(a).unwrap(),fs::read(b).unwrap()),Err(e)=>panic!("{e}")}
}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert_eq!(a.len(),6);
 let src=Path::new(&a[1]);let id=a[2].parse::<usize>().unwrap();let rt=a[3].parse::<usize>().unwrap();
 let expected=Path::new(&a[4]);let dst=Path::new(&a[5]);
 let (typed,sha)=read(Path::new("normal1-typed.json"));assert_eq!(sha,"2adfb1d6a4fb1069cbb65e6d31bc18b7f912bfd72ed1b6a71884d0900180791f");
 let p=src.join(format!("plan-{H}.json"));assert_eq!(fs::read(&p).unwrap(),fs::read(expected).unwrap());
 let (plan,ph)=read(&p);assert_eq!(plan["node"],id);assert_eq!(plan["rt"],rt);
 let plan_values=plan["leaves"].as_array().unwrap().iter().map(|x|x.to_string()).collect::<BTreeSet<_>>();
 let (f,fh)=read(&src.join("priority-normal1-finish.json"));assert_eq!(f["node"],id);assert_eq!(f["rt"],rt);assert_eq!(f["q"],plan["q"]);assert_eq!(f["partial_normal"],1);
 let typed=typed["by_id"].as_array().unwrap().iter().find(|x|v(&x[0])==id).unwrap();
 let mut files=vec![];let mut sm=Sha256::new();
 for row in typed[2].as_array().unwrap(){if v(&row[3])!=rt{continue}
  assert_eq!(v(&row[0]),1);assert!(plan_values.contains(&row.to_string()));
  let n=format!("n1-k{}-h{}-r{}-i{}-j{}.json",v(&row[1]),v(&row[2]),v(&row[4]),v(&row[5]),v(&row[6]));
  let (x,digest)=read(&src.join(&n));assert_eq!(x["node"],id);assert_eq!(x["q"],plan["q"]);assert_eq!(x["normal_slot"],*row);
  let num=x["num"].as_str().unwrap().parse::<BigInt>().unwrap();let den=x["den"].as_str().unwrap().parse::<BigInt>().unwrap();
  assert!(den>0.into());assert_eq!(num.gcd(&den),1.into());
  sm.update(format!("{n}\t{digest}\n"));files.push(n);
 }
 assert!(!files.is_empty());assert_eq!(files.len(),v(&f["receipts"]));
 fs::create_dir_all(dst).unwrap();
 link(&p,&dst.join(format!("plan-{H}.json")));
 for n in &files{link(&src.join(n),&dst.join(n));}
 link(&src.join("priority-normal1-finish.json"),&dst.join("priority-normal1-finish.json"));
 println!("{}",json!({"node":id,"rt":rt,"normal":1,"typed_leaves":files.len(),"receipt_chain":format!("{:x}",sm.finalize()),"plan_sha":ph,"finish_sha":fh,"no_full_shard_admission":true}));
}
