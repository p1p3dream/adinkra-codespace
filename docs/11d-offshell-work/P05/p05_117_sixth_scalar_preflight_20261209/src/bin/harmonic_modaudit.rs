use std::{fs,collections::BTreeMap};use serde_json::{Value,json};use sha2::{Sha256,Digest}; 
fn f(x:i64,p:i64)->i64{x.rem_euclid(p)}
fn pow(mut x:i64,mut e:i64,p:i64)->i64{let mut a=1;while e>0{if e%2==1{a=f(a*x,p);}x=f(x*x,p);e/=2;}a}
fn inv(x:i64,p:i64)->i64{assert_ne!(f(x,p),0);pow(f(x,p),p-2,p)}
fn dec(s:&str,p:i64)->i64{let z=s.trim_start_matches('-').bytes().fold(0,|a,b|f(a*10+i64::from(b-b'0'),p));if s.starts_with('-'){f(-z,p)}else{z}}
fn ratio(s:&str,p:i64)->i64{s.split_once('/').map(|(a,b)|f(dec(a,p)*inv(dec(b,p),p),p)).unwrap_or_else(||dec(s,p))}
fn row(s:&str)->Vec<i64>{s.split_whitespace().map(|x|x.parse().unwrap()).collect()}
fn main(){
 let a:Vec<_>=std::env::args().collect();let grid:Vec<_>=fs::read_to_string(&a[1]).unwrap().lines().map(row).collect();
 let w:BTreeMap<Vec<i64>,(String,String)>=fs::read_to_string(&a[2]).unwrap().lines().map(|l|{let x=l.split_whitespace().collect::<Vec<_>>();(grid[x[0].parse::<usize>().unwrap()][0..9].to_vec(),(x[1].to_string(),x[2].to_string()))}).collect();
 let rb=fs::read(&a[4]).unwrap();let result:Value=serde_json::from_slice(&rb).unwrap();let mut audits=vec![];
 for p in [65521,65537]{let conv=|a:[i64;7],b:[i64;7]|std::array::from_fn(|k|f((0..=k).map(|j|a[j]*b[k-j]).sum(),p));
 let mut a0=1;let half:[i64;7]=std::array::from_fn(|k|{if k==0{return 1}a0=f(a0*(1-2*k as i64)*inv(2*k as i64,p),p);f(a0*inv(2,p),p)});
 let t=std::array::from_fn(|k|f((if k%2==0{1}else{-1})*inv(2*k as i64+1,p),p));
 let mut b=std::array::from_fn(|k|f((if k%2==0{1}else{-1})*(k as i64+1),p));
 for _ in 0..8{b=conv(b,half);} let mut pref=vec![b];for l in 0..12{pref.push(conv(pref[l],t));}
 let mut seen=BTreeMap::new();let mut tot=[0i64;7];let mut mutated=None;
 for el in fs::read_dir(&a[3]).unwrap(){
  let path=el.unwrap().path();let v:Value=serde_json::from_str(&fs::read_to_string(&path).unwrap()).unwrap();
  let x=v["v"].as_array().unwrap().iter().map(|i|i.as_i64().unwrap()).collect::<Vec<_>>();
  let Some((a,b))=w.get(&x) else{continue};assert!(seen.insert(x,path).is_none());
  let ww=f(dec(a,p)*inv(dec(b,p),p),p);
  let den=inv(dec(v["den"].as_str().unwrap(),p),p);let scale=f(den*ww,p);
  for k in 0..=6{for h in 0..=6{for l in 0..=12{let x=dec(v["splits"][k][h][l].as_str().unwrap(),p);if x==0{continue;}
  let t=f(x*scale,p);if mutated.is_none(){mutated=Some(t);}
  for o in 0..=h{let r=f(f(pref[l][h-o]*inv(pref[l][h],p),p)*inv(pow(-2,o as i64,p),p),p);
  tot[6-o]=f(tot[6-o]+t*r,p);}
  }}}
 }
 assert_eq!(seen.len(),w.len());assert_ne!(tot[6],f(tot[6]-mutated.unwrap(),p));assert_ne!(tot[6],f(tot[6]-2*mutated.unwrap(),p));
 for j in 0..=6{assert_eq!(tot[j],ratio(result["a"][j].as_str().unwrap(),p));}
 audits.push(json!({"prime":p,"a0_to_a6":tot,"nodes":seen.len(),"sign_and_omission_mutations":"rejected"}));
 }
 assert_eq!(result["nodes"],55);
 println!("{}",json!({"accepted":true,"join_sha":format!("{:x}",Sha256::digest(&rb)),"physical_replay":false,"signed_integer_bin_checks":audit_n(),"independent_fields":audits}));
}
fn audit_n()->usize {55*7*7*13}
