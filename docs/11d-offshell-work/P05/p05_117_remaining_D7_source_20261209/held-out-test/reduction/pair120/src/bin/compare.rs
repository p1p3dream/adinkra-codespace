use anyhow::{ensure,Result};
use serde_json::{Value,json};
use sha2::{Sha256,Digest};
use std::{collections::BTreeMap,fs};
fn h(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn main()->Result<()>{
 let a:Vec<_>=std::env::args().collect();
 ensure!(a.len()==4,"compare OPERATOR_TABLES_JSON PAIR_EXACT_TSV NEW_EXTRACT_JSON");
 let raw=fs::read(&a[1])?;
 let root:Value=serde_json::from_slice(&raw)?;
 let full=root.get("pair").is_some();
 if full{ensure!(h(&raw)=="3ab323218b0989e4973b5ce57ef92d57630b332a57758afcfcc5fa91ddb991e1","archive SHA");}
 let pair=if full{&root["pair"]}else{&root};
 let extract=serde_json::to_vec(pair)?;
 let published=fs::read(&a[2])?;
 ensure!(h(&published)=="3d7e83cc25f394b3e33adcfdac886d24ebb6a8009b83c11d2661d4fadb10e24a");
 let mut ours=BTreeMap::new();
 for line in std::str::from_utf8(&published)?.lines().skip(1){
  let z:Vec<i64>=line.split('\t').map(|v|v.parse().unwrap()).collect();
  ensure!(z.len()==6&&(0..65521).contains(&z[5])&&z[5]!=0);
  ensure!(ours.insert((z[0] as u16,z[1] as u16),z[5]).is_none());
 }
 let cols=pair.as_object().unwrap();ensure!(cols.len()==120);
 let mut archived=BTreeMap::new();
 for (str,v) in cols{
  let k=str.parse::<u16>()?;ensure!(k.count_ones()==3&&k<1024);
  for w in v.as_array().unwrap(){
   let w=w.as_array().unwrap();ensure!(w.len()==2);
   let t=w[0].as_u64().unwrap() as u16;let c=w[1].as_i64().unwrap();
   ensure!(t.count_ones()==2&&(1..65521).contains(&c)&&archived.insert((k,t),c).is_none());
  }
 }
 ensure!(ours==archived,"termwise discrepancy in exact specialization, archive vs exact 120");
 // A distinction between an extract replay and the genuine full-archive binding is intentional.
 if full{
  use std::io::Write;
  let mut f=fs::OpenOptions::new().create_new(true).write(true).open(&a[3])?;
  f.write_all(&extract)?;f.sync_all()?;
 }
 println!("{}",json!({"archive_source_sha":if full{Some(h(&raw))}else{None},"archive_pair_extract_sha":h(&extract),"exact_table_sha":h(&published),"columns":120,"nonzero_entries":ours.len(),"all_termwise_equal":true,"all_implied_zeros_equal":true,"scope":"only archived pair algebra; no seed or physical input evaluated"}));
 Ok(())
}
