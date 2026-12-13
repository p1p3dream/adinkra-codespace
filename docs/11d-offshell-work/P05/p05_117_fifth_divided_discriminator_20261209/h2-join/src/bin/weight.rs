use std::{fs,process::Command,collections::BTreeMap as B};use serde_json::Value;use sha2::{Digest,Sha256};
fn pin(f:&str,w:&str)->Vec<u8>{let x=fs::read(f).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&x)),w);x}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let raw=pin(&a[1],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let g=|w:usize,i:usize,j:usize|{let p=72+2*(1024*w+32*i+j);i16::from_le_bytes([raw[p],raw[p+1]]) as i64};
 let diag:[[i64;16];4]=std::array::from_fn(|l|{let a=l+2;let b=l+7;let f=|i,j|(0..32).map(|k|g(a,i,k)*g(b,k,j)-g(b,i,k)*g(a,k,j)).sum::<i64>();
 for i in 0..32{for j in 0..32{if i!=j{assert_eq!(f(i,j),0);}else if i<16{assert_eq!(f(i,i),f(i+16,i+16));}}}
 std::array::from_fn(|i|f(i,i))});
 let wt=|u:u8,m:u16|-> [i64;4] {std::array::from_fn(|l|{
 let v=diag[l];let a=(0..8).map(|i|v[i]*if u>>i&1==0{1}else{-1}).sum::<i64>();
 let b=(0..16).filter(|&i|m>>i&1!=0).map(|i|v[i]).sum::<i64>();
 2*b+a
 })}; // twice native right weight; this avoids fractions.
 let d:Value=serde_json::from_slice(&pin(&a[2],"526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b")).unwrap();
 let mut dr=B::new();for x in d["literal_read"].as_array().unwrap(){let r=x[0].as_i64().unwrap();let u=x[1].as_u64().unwrap()as u8;let m=x[2].as_u64().unwrap()as u16;
 let w=wt(u,m);*dr.entry((r,w[0],w[1]-w[2],w[2]-w[3])).or_insert(0)+=1;}
 assert_eq!(dr.len(),5);assert!(dr.keys().all(|(r,a,b,c)|*a==4*r-8&&*b==0&&*c==0));
 println!("detector rows (r, doubled H0, H1-H2, H2-H3) {dr:?}");
 pin(&a[3],"8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796");let src=Command::new("gzip").args(["-dc",&a[3]]).output().unwrap();assert!(src.status.success());let x:Value=serde_json::from_slice(&src.stdout).unwrap();let mut sr=B::new();
 for z in x["entries"].as_array().unwrap(){let r=z[1].as_i64().unwrap();let u=z[2].as_u64().unwrap()as u8;let m=z[3].as_array().unwrap().iter().map(|i|1u16<<i.as_u64().unwrap()).sum();
 let v=wt(u,m);*sr.entry((r,v[0],v[1]-v[2],v[2]-v[3])).or_insert(0)+=1;}
 assert_eq!(sr.len(),5);assert!(sr.keys().all(|(r,a,b,c)|*a==4*r-8&&*b==0&&*c==0));
 println!("seed rows (r, doubled H0, H1-H2, H2-H3) {sr:?}");
}
