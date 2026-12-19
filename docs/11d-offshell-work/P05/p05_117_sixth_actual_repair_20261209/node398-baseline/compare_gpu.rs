use serde_json::{json,Value}; use std::{fs,path::Path,collections::BTreeSet};
fn read(p:&Path)->Value {serde_json::from_slice(&fs::read(p).unwrap()).unwrap()}
fn names(d:&Path)->BTreeSet<String>{fs::read_dir(d).unwrap().map(|x|x.unwrap().file_name().to_str().unwrap().to_string()).filter(|s|s.starts_with('n')&&s.ends_with(".json")).collect()}
fn main(){let ap=std::env::args().nth(1).unwrap();let d=Path::new(&ap);let c=d.join("cpu");let g=d.join("gpu");let roster="7083b2776fe41a554eb3b1bde6ba32995d770ff683aa22a2cd3fe7b173729c48";
let plan=read(&c.join(format!("plan-{roster}.json")));let keys=names(&g);let base=names(&c); assert!(keys.is_subset(&base)); assert_eq!(base.len(),204); let mut seen=BTreeSet::new();
for s in plan["leaves"].as_array().unwrap(){let f=format!("n{}-k{}-h{}-r{}-i{}-j{}.json",s[0],s[1],s[2],s[4],s[5],s[6]);assert!(seen.insert(f.clone()));let x=read(&c.join(&f));assert_eq!((&x["normal_slot"],x["node"].as_u64(),x["q"].as_u64()),(s,Some(398),Some(9)));assert_eq!(x["engine"],"rolling stripes");assert!(x["den"].as_str().unwrap().parse::<num_bigint::BigInt>().unwrap()>0.into());
if keys.contains(&f){let y=read(&g.join(f));assert_eq!(y["engine"],"rolling cuda40");for a in ["node","q","normal_slot","num","den"]{assert_eq!(x[a],y[a],"{a} slot {s}");}}}
assert_eq!(base,seen);println!("{}",json!({"cpu":204,"gpu_exact_matches":keys.len(),"complete":keys==base,"plan_roster":roster,"node":398,"rt":2}));}
