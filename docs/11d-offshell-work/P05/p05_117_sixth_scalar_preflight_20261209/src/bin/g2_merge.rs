use std::{fs,collections::BTreeSet};use serde_json::{Value,json};use sha2::{Sha256,Digest};use num_bigint::BigInt as Z;
fn zz(x:&Value)->Z{x.as_str().unwrap().parse().unwrap()}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert!(a.len()>=6);
 let mut baseline=None;let mut plan=[();5].map(|_|(0u64,BTreeSet::new(),0u64));let mut sums=vec![vec![vec![Z::from(0);13];7];7];let mut leases=vec![];let mut time=0f64;let mut max_read=0u64;let mut max_cloud=0u64;
 for f in &a[1..]{
 let b=fs::read(f).unwrap();let sha=format!("{:x}",Sha256::digest(&b));let v:Value=serde_json::from_slice(&b).unwrap();
 assert_eq!(v["order"],6);assert_eq!(v["variant"],"cartan-g2-projected-slice");
 let r=v["selected_rt"].as_u64().unwrap();assert!(r<5);let part=v["selected_part"].as_u64().unwrap_or(0);let parts=v["part_count"].as_u64().unwrap_or(1);let (p,b,sz)=&mut plan[r as usize];if *p==0{*p=parts;}assert_eq!(*p,parts);assert!(part<parts&&b.insert(part));*sz+=v["detector_count"].as_u64().unwrap_or([2204,2090,1782,228,10][r as usize]);leases.push(json!([r,part,parts,sha,v["producer_sha"]]));
 let count=v["terminal_reads"].as_u64().unwrap();assert!(count<120_000_000);max_read=max_read.max(count);
 let cc=v["cloud"].as_array().unwrap().iter().map(|m|m.as_u64().unwrap()).max().unwrap();assert!(cc<2_000_000);max_cloud=max_cloud.max(cc);
 time+=v["seconds"].as_f64().unwrap();
 if let Some((i,c,q,d))=&baseline{assert_eq!((&v["id"],&v["v"],&v["q"],&v["den"]),(i,c,q,d));}
 else{baseline=Some((v["id"].clone(),v["v"].clone(),v["q"].clone(),v["den"].clone()));}
 for(k,row)in sums.iter_mut().enumerate(){let mut check=Z::from(0);for(h,e)in row.iter_mut().enumerate(){for(l,out)in e.iter_mut().enumerate(){let x=zz(&v["splits"][k][h][l]);check+=&x;*out+=x;}}
 assert_eq!(check,zz(&v["nums"][k]));}
 }
 for (i,(p,b,z)) in plan.into_iter().enumerate(){assert!(p>0);assert_eq!(b,(0..p).collect());assert_eq!(z,[2204,2090,1782,228,10][i]);}leases.sort_by_key(|v|(v[0].as_u64().unwrap(),v[1].as_u64().unwrap()));let (id,v,q,den)=baseline.unwrap();
 let nums=sums.iter().map(|e|e.iter().flat_map(|n|n.iter()).cloned().sum::<Z>().to_string()).collect::<Vec<_>>();
 let spl=sums.iter().map(|e|e.iter().map(|n|n.iter().map(ToString::to_string).collect::<Vec<_>>()).collect::<Vec<_>>()).collect::<Vec<_>>();
 println!("{}",json!({"order":6,"id":id,"v":v,"q":q,"den":den,"nums":nums,"splits":spl,"variant":"g2-projected-five-disjoint-detector-r","producer_slices":leases,"terminal_reads":max_read,"max_slice_terminal_reads":max_read,"max_slice_cloud":max_cloud,"seconds":time}));
}
