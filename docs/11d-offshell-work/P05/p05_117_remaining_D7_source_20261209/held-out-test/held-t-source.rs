// Domain completion on the frozen second held-out row. No physical seed input.
#[allow(dead_code)] mod raw;
use serde_json::{Value,json}; use sha2::{Sha256,Digest}; use std::{collections::HashMap,fs};
fn hash(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn main(){let f=std::env::args().nth(1).unwrap();let w=fs::read(f).unwrap();assert_eq!(hash(&w),"84a190eff9eaf93e4028636196473da06fb72ed57dc92226767a196047f50b80");
let pair:Value=serde_json::from_slice(&w).unwrap();let t:[u32;4]=serde_json::from_value(pair["new_sites"][1].clone()).unwrap();assert_eq!(t,[1,180,30,49023]);
let mut results=vec![];for (deg,expected) in [(3,560),(5,4368),(7,11440)]{let dom=(0..65536u32).filter(|m|m.count_ones()==deg).collect::<Vec<_>>();assert_eq!(dom.len(),expected);let mut out=vec![];let mut blocks=vec![];
for (i,chunk) in dom.chunks(64).enumerate(){let mut meter=raw::Meter::new();let mut cache=HashMap::new();let mut items=0;for m in chunk{for (v,x) in raw::word(t,*m,&mut meter,&mut cache,&mut items){assert!(v<256 && (1..65521).contains(&x));out.push((*m,v,x));}}blocks.push(json!([i*64,chunk.len(),chunk[0],chunk.last()]));}
let b=serde_json::to_vec(&out).unwrap();let name=format!("raw{deg}-t.json");fs::write(&name,&b).unwrap();results.push(json!({"degree":deg,"domain":expected,"nonzero":out.len(),"sha":hash(&b),"file":name,"blocks":blocks}));}
println!("{}",serde_json::to_string_pretty(&json!({"tuple":t,"candidate_pair_sha":hash(&w),"reference_norm":1,"c":41224,"prime":65521,"bank":results,"seed_visits":0,"scope":"letter and vacuum input only; no selected pole or rank"})).unwrap());}
