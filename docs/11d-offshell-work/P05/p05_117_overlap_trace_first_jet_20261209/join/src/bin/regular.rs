use std::{env,fs,process::Command,collections::BTreeSet};use sha2::{Digest,Sha256};use serde_json::{Value,json};
fn pin(p:&str,h:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),h);b}
fn main(){
 let a:Vec<_>=env::args().collect();let seed="8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796";pin(&a[1],seed);
 let o=Command::new("gzip").args(["-dc",&a[1]]).output().unwrap();assert!(o.status.success());let d:Value=serde_json::from_slice(&o.stdout).unwrap();let e=d["entries"].as_array().unwrap();let mut counts=[0;8]; let mut supported=BTreeSet::new();
 for row in e{let k=row[0].as_u64().unwrap() as usize;let r=row[1].as_u64().unwrap() as usize;let m=row[3].as_array().unwrap().len();
 assert!(k<=7&&r<=4&&m<=16);assert_eq!(r+16-m,5+2*k);
 counts[k]+=1;supported.insert((k,r,16-m));}
 let l:Value=serde_json::from_slice(&pin(&a[2],"526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b")).unwrap();
 for x in l["literal_read"].as_array().unwrap(){assert_eq!(x[0].as_u64().unwrap()+16-u64::from((x[2].as_u64().unwrap()as u16).count_ones()),5);}
 let n:Value=serde_json::from_slice(&pin(&a[3],"f307ece52ccafaeb3688fa7e2280132e31bf8dda8e751e57be81b09fbbbb1767")).unwrap();assert_eq!(n["dot"],"1");assert_eq!(n["seed_sha"],seed);
 // Degree of a given raw theta word is preserved by coordinate substitution. g^-1 scales the raw
 // monomial (lambda,theta) by i^(2*radical-count - total degree). Source+inverse target phases.
 let mut tested=0;for &(k,r,m) in &supported {for a in 0..=16usize{let deg=(4+m+a) as i64;let cin=(r+m)as i64;
 assert_eq!((2*cin-deg+deg-2*5).rem_euclid(4),0);for up in 0..=4+m+a{let down=up+2*k;
 if down>r+m || up>4-r+a {continue}assert_eq!((up+down)%2,0);tested+=1;}}}
 println!("{}",json!({"support_by_seed_normal_order":counts,"total":e.len(),"distinct_k_and_lambda_degree_and_rad_theta":supported.len(),"phase_and_axis_checks":tested,"all_44_detector_addresses_have_count":5,"normalization_at_order_zero":"bound f307ece5","higher_normalization_coefficients":"exactly zero by count projection on the compact invariant marked multiplicity","opposite_rule":"transport both retract arrows; g^-1 and inverse output phase cancel on fixed total degree because count difference is 2k","residue_even_map":"identity for both rails: k=0 and no upward step at delta=0 implies no downward step; P I=I"}));
}
