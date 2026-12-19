use serde_json::{Value,json};use sha2::{Digest,Sha256};use std::{fs,collections::{BTreeMap,BTreeSet}};
fn h(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn pin(p:&str,s:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(h(&b),s,"pin {p}");b}
fn main(){
 let a:Vec<_>=std::env::args().collect();let b=pin(&a[1],"7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1");
 let tab:Value=serde_json::from_slice(&b).unwrap();let mut nonempty=BTreeSet::new();
 for r in 0..5{for u in 0..256{
  for p in tab["parity"][r][u].as_array().unwrap(){assert!(nonempty.insert((r as u8,u as u8,p.as_u64().unwrap()as u8)));}
 }}
 let pinfile=pin(&a[2],"5b9ea7008df29823c6ead919856997533a54287f2f2a88a328bfec14cb2506e7");
 let mut seen=BTreeMap::new();
 for line in std::str::from_utf8(&pinfile).unwrap().lines(){let v:Vec<_>=line.split('\t').collect();
  let s:Vec<((u8,u8,u8),Vec<u16>)>=serde_json::from_slice(&pin(&format!("{}/{}.json",a[3],v[0]),v[2])).unwrap();
  for (k,m) in s {
   assert_eq!(nonempty.contains(&k),!m.is_empty(),"masks {k:?}");
   if let Some(a)=seen.insert(k,m.clone()){assert_eq!(a,m);}
  }
 }
 let absence=nonempty.iter().filter(|k|!seen.contains_key(k)).collect::<Vec<_>>();
 println!("{}",serde_json::to_string_pretty(&json!({"archive_pins_sha":h(&pinfile),"table_sha":h(&b),"verified_partitions":seen.len(),"verified_nonempty":nonempty.len()-absence.len(),"table_nonempty":nonempty.len(),"nonempty_table_partitions_not_in_archived_proofs":absence,"seed_access":false})).unwrap());
}
