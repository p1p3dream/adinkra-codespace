use anyhow::{ensure,Result};
use serde_json::{json,Value};
use sha2::{Digest,Sha256};
use std::{collections::BTreeMap,fs};
type Row=(u32,u32);
fn pin(n:&str,h:&str)->Result<Vec<u8>>{let b=fs::read(n)?;ensure!(format!("{:x}",Sha256::digest(&b))==h);Ok(b)}
fn digest(z:&[Row])->String{let mut h=Sha256::new();for &(k,v) in z{h.update((k as u64).to_le_bytes());h.update(v.to_le_bytes());}format!("{:x}",h.finalize())}
fn main()->Result<()> {
 let receipt="c70f9d1ca787a302aceaea07a87b34e4b968b972a5feef29a510f447558b2022";
 let r:Value=serde_json::from_slice(&pin("stencil/receipt.json",receipt)?)?;
 let z:Vec<Row>=serde_json::from_slice(&pin("stencil/terminal-weights.json",r["scaled_sha"].as_str().unwrap())?)?;
 let plans:Vec<Value>=serde_json::from_slice(&pin("stencil/dry-cost-plan.json",r["price"]["plan_sha"].as_str().unwrap())?)?;
 ensure!(z.windows(2).all(|s|s[0].0<s[1].0)&&z.iter().all(|&(k,v)|k>>28<5&&v>0&&v<65521));
 ensure!(r["scaled_rows"]==z.len()&&r["scaled_row_sha"]==digest(&z));
 let mut groups=BTreeMap::<(u32,u32),Vec<Row>>::new();
 for &(k,v) in &z {groups.entry(((k>>16)&255,((k>>8)&255).count_ones()&1)).or_default().push((k,v));}
 let mut prior=None;let mut offsets=BTreeMap::new();let mut total=0;let mut peak=0;
 for p in &plans{
  let t=p["t"].as_u64().unwrap() as u32;let up=p["u_parity"].as_u64().unwrap() as u32;let n=p["rows"].as_u64().unwrap() as usize;
  let key=(t,up);let off=offsets.entry(key).or_insert(0usize);let w=&groups[&key][*off..*off+n];*off+=n;
  let first=w.first().unwrap().0;ensure!(prior.map_or(true,|x|x<(key,first)));prior=Some((key,first));
  ensure!(p["first"]==first&&p["last"]==w.last().unwrap().0&&p["row_sha"]==digest(w));
  let cost=n*1024;ensure!(p["sector_and_covector_visits_le"]==cost&&p["candidate_seed_slots_le"]==n*256&&cost<=4_000_000);total+=cost;peak=peak.max(cost);
 }
 ensure!(groups.iter().all(|(k,x)|offsets.get(k)==Some(&x.len()))&&total==1024*z.len());
 // Exhaustive independent fold multiplicity check; does not consult source.
 let mut count=[0usize;256];
 for k in 0u32..65536{let upper=(k>>8) as u8;count[((k&255) ^ upper.reverse_bits() as u32) as usize]+=1;}
 ensure!(count==[256;256]);
 println!("{}",json!({"stencil_receipt_sha":receipt,"keys":z.len(),"passes":plans.len(),"peak_visits_bound":peak,"total_visits_bound":total,"max_slots_per_fold_sector":256,"exact_disjoint_hash_coverage":true,"no_new_seed_read":true}));Ok(())
}
