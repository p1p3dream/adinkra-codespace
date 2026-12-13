use num_bigint::BigInt;use num_rational::BigRational as Q;use serde_json::Value;use sha2::{Sha256,Digest};use std::{collections::BTreeMap as B,fs,process::Command};
fn q(x:i64)->Q{Q::from_integer(BigInt::from(x))}
fn s(n:u32)->i64{if n%2==0{1}else{-1}}
fn h(i:usize)->i64{s((i&5).count_ones())}
fn sha(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn g(i:usize,u:u8)->Option<(u8,i64)>{let j=i.min(15-i);let b=1<<j;if (u&b!=0)!=(i<8){return None}Some((u^b,s((u&(b-1)).count_ones())*if i<8{-2*h(j)}else{1}))}
fn add<T:Ord+Copy>(a:&mut B<T,Q>,k:T,v:Q){if v!=q(0){*a.entry(k).or_insert_with(||q(0))+=v;}}
fn main(){
 let args:Vec<_>=std::env::args().collect();
 let gpack=fs::read(&args[1]).unwrap();assert_eq!(sha(&gpack),"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let ga=|v:usize,i:usize,j:usize|{let p=72+2*(1024*v+32*i+j);i16::from_le_bytes([gpack[p],gpack[p+1]]) as i64};
 let rmat:Vec<_>=(0..16).flat_map(|i|(0..16).filter_map(move|j|{let c=(0..16).map(|k|ga(0,i,k)*ga(7,k,j)).sum::<i64>();(c!=0).then_some((i,j,c))})).collect();
 assert_eq!((0..16).map(|k|ga(0,0,k)*ga(0,k,0)).sum::<i64>(),1);
 for &i in &[0,3,13,14]{assert!((0..16).filter(|&j|ga(0,i,j)!=0).eq([i]));}
 let mut spin:Vec<B<u8,Q>>=vec![B::new();256];
 for u in 0..=255u8{for &(j,i,c) in &rmat{if let Some((v,x))=g(15-i,u){if let Some((w,y))=g(j,v){
 add(&mut spin[u as usize],w,q(-c*h(i)*x*y)/q(4));
 }}}}
 let det=fs::read(&args[2]).unwrap();assert_eq!(sha(&det),"526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b");
 let det:Value=serde_json::from_slice(&det).unwrap();
 let rails=[0,3,13,14];let mask:u16=rails.iter().map(|&i|1u16<<i).sum();
 let mut cov=B::new();for v in det["literal_read"].as_array().unwrap(){
 let r=v[0].as_u64().unwrap()as u8;let u=v[1].as_u64().unwrap()as u8;let mo=v[2].as_u64().unwrap()as u16;
 if r>2||mo&mask!=mask{continue}let mi=mo^mask;
 let exterior= s(rails.iter().map(|i|(mi&((1<<i)-1)).count_ones()).sum());
 let leg=rails.iter().map(|&i|h(i)*ga(0,i,i)).product::<i64>();
 let w=Q::new(v[3].as_str().unwrap().parse().unwrap(),v[4].as_str().unwrap().parse().unwrap());
 // -4 is the native left W4 entry. Four parity flips give +1.
 assert!(cov.insert((r+2,u,mi),w*q(-4*leg*exterior)/q(16)).is_none());
 }
 assert_eq!(cov.len(),15);
 let fw=|(u,m):(u8,u16)|->B<(u8,u16),Q>{
 let mut t=B::new();for (&v,c) in &spin[u as usize]{add(&mut t,(v,m),c.clone());}
 for &(i,j,c) in &rmat{let bit=1u16<<j;if m&bit==0{continue;}let w=m^bit;let dest=1u16<<i;if w&dest!=0{continue;}
 // Contraction then left wedge, not reverse sorted-bit gather.
 let v=s((m&(bit-1)).count_ones())*s((w&(dest-1)).count_ones());
 add(&mut t,(u,w|dest),q(v*c));}
 t
 };
 let payload=fs::read(&args[3]).unwrap();assert_eq!(sha(&payload),"8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796");
 let unpack=Command::new("gzip").args(["-dc",&args[3]]).output().unwrap();assert!(unpack.status.success());
 let j:Value=serde_json::from_slice(&unpack.stdout).unwrap();
 let mut sum=q(0);let mut potential=0;let mut hit=0;
 for x in j["entries"].as_array().unwrap(){
 if x[0].as_i64()!=Some(3){continue}
 let r=x[1].as_u64().unwrap() as u8;if r<2{continue}
 let u=x[2].as_u64().unwrap() as u8;
 let m=x[3].as_array().unwrap().iter().map(|i|1u16<<i.as_u64().unwrap()).sum();
 let mut v=q(0);
 for (k,a) in fw((u,m)){for ((w,n),b) in fw(k){if let Some(c)=cov.get(&(r,w,n)){v+=&a*b*c;}}}
 potential+=1;if v==q(0){continue}hit+=1;
 let n=x[4].to_string().parse::<BigInt>().unwrap();let d=x[5].to_string().parse::<BigInt>().unwrap();
 sum+=v*Q::new(n,d);
 }
 let raw_result=&sum*q(-4);
 let expected=Q::new("5713541921063664160695280181771".parse().unwrap(),"8400836870289242937038935168".parse().unwrap());
 assert_eq!(raw_result,expected);assert_eq!(hit,67);
 println!("Forward R twice, independent radical contract/wedge and theta word sign: checked {potential} sealed k3 source rows, {hit} nonzero joins, exact {raw_result}.");
}
