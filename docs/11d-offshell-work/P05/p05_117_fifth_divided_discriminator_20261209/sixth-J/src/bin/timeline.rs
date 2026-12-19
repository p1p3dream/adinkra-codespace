use sha2::{Sha256,Digest};
use std::{fs,time::UNIX_EPOCH};
fn main(){
let mut v=vec![];
for f in fs::read_dir("nodes").unwrap(){
let f=f.unwrap();let at=f.metadata().unwrap().modified().unwrap().duration_since(UNIX_EPOCH).unwrap().as_nanos();
let i:f64=f.path().file_stem().unwrap().to_str().unwrap().parse().unwrap();let b=fs::read(f.path()).unwrap();
v.push((at,i as usize,format!("{:x}",Sha256::digest(&b))));}
v.sort_unstable();assert_eq!(v.len(),36);
for (at,i,h) in v{println!("{at}\t{i}\t{h}");}
}
