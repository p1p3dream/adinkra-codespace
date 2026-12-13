use std::{fs,process::Command,collections::BTreeMap as B};
use num_bigint::BigInt;use num_rational::BigRational as Q;use sha2::{Sha256,Digest};use serde_json::Value;
fn q(n:i64)->Q{Q::from_integer(n.into())}
fn s(n:u32)->i64{if n%2==0{1}else{-1}}
fn h(i:usize)->i64{s((i&5).count_ones())}
fn bind(p:&str,w:&str)->Vec<u8>{let x=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&x)),w);x}
fn parity(w:&[usize])->i64{s(w.iter().enumerate().map(|(i,x)|w[i+1..].iter().filter(|y|x>y).count() as u32).sum())}
fn word(mask:u16)->(Vec<usize>,i64){
 let mut w=vec![];for i in 0..8{for j in [i,15-i]{if mask>>j&1!=0{w.push(j);}}}
 let p=parity(&w);(w,p)
}
fn spin(w:&[usize],u:u8)->Option<(u8,i64)>{
 let mut x=u;let mut y=1;let mut i=w.len();
 while i>0{i-=1;let j=w[i];let p=j.min(15-j);let bit=1<<p;
 if i>0&&w[i-1]==15-j {i-=1;y*=h(p)*if x&bit!=0{1}else{-1};}
 else{if (x&bit!=0)==(j<8){return None;}y*=s((x&(bit-1)).count_ones())*if j<8{1}else{2*h(p)};x^=bit;}
 }Some((x,y))
}
fn step(m:u16,i:usize,down:bool,reverse:bool)->Option<(u16,i64)>{
 let b=1<<if down{i}else{15-i};if (m&b!=0)!=(down==reverse){return None;}
 Some((m^b,s((m&(b-1)).count_ones())*if down{1}else{h(i)}))
}
type W=B<(u8,u16),i64>;
fn add(o:&mut W,k:(u8,u16),c:i64){if c!=0{*o.entry(k).or_default()+=c;}}
fn rack(w:&[usize],m:u16,reverse:bool)->W{
 let mut blocks=vec![];let mut i=0;
 while i<w.len(){if i+1<w.len()&&w[i]+w[i+1]==15{blocks.push((w[i],Some(w[i+1])));i+=2;}
 else{blocks.push((w[i],None));i+=1;}}
 if !reverse{blocks.reverse();}
 let mut o=W::from([((0,m),1)]);
 for (i,j) in blocks{let mut tmp=W::new();
 for ((d,m),v) in o{
   if let Some(j)=j{
   let (a,b)=if reverse{(i,j)}else{(j,i)};
   for x in [false,true]{if let Some((mi,c))=step(m,a,x,reverse){
    for y in [false,true]{if let Some((mo,k))=step(mi,b,y,reverse){add(&mut tmp,(d+u8::from(x)+u8::from(y),mo),v*c*k);}}
   }}
   add(&mut tmp,(d+1,m),-v*h(i));
   }else{for x in [false,true]{if let Some((mi,c))=step(m,i,x,reverse){add(&mut tmp,(d+u8::from(x),mi),c*v);}}}
 }
 tmp.retain(|_,x|*x!=0);o=tmp;
 }
 o
}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let j:Value=serde_json::from_slice(&bind(&a[1],"1ca1d4d22cc441bc34321aa7d018ad90d57a622dade1fcf5d26b39279613e9d9")).unwrap();
 let mut om=vec![[0i64;256];256]; // numerator over 4 for Omega
 for g in j["sectors"].as_array().unwrap(){let w=match g["dimension"].as_i64().unwrap(){44=>21,84=>-11,_=>0};
 for x in g["entries"].as_array().unwrap(){
 let n=x[2].as_str().unwrap().parse::<i64>().unwrap();let d=x[3].as_str().unwrap().parse::<i64>().unwrap();assert_eq!(4%d,0);
 om[x[0].as_u64().unwrap() as usize][x[1].as_u64().unwrap()as usize]+=w*n*(4/d);
 }}
 let nn:i64=(0..256).flat_map(|i|(0..256).map(move|j|(i,j))).map(|(i,j)|om[i][j]*om[j][i]).sum();
 assert_eq!(q(nn)/q(16*256),q(231)/q(2));
 let gam=bind(&a[2],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let mut hh=[0;16];for i in 0..16{for j in 0..16{
 let p=72+2*(32*i+j);let z=i16::from_le_bytes([gam[p],gam[p+1]]) as i64;
 if i==j {assert_eq!(z.abs(),1);hh[i]=z*h(i);}else{assert_eq!(z,0);}
 }}
 let mut form=B::new();
 for rad in 0..=65535u16{if rad.count_ones()!=8{continue}
 let label=rad.reverse_bits();let (w,sg)=word(label);
 let mut z=0i64;for i in 0..=255u8{if let Some((j,c))=spin(&w,i){z+=om[i as usize][j as usize]*c;}}
 let a8=(0..16).filter(|i|rad>>i&1!=0).map(|i|hh[i]).product::<i64>(); // reversed 8 labels has even permutation.
 if z!=0{form.insert(rad,z*sg*a8);}
 }
 let mut fw_checks=0;
 for (&mask,_) in form.iter().take(40){let (w,_)=word(mask);for m in [0u16,0x1234,0x5555,0xaaaa,0x8709,65535]{
 for ((k,n),v) in rack(&w,m,true){assert_eq!(rack(&w,n,false).get(&(k,m)),Some(&v));fw_checks+=1;}
 }}
 let mut t=String::new();for (&m,&v) in &form{t+=&format!("{m}\t{v}\n");}
 fs::write(&a[3],t).unwrap();
 println!("Omega norm 231/2; raw Gamma0 common-leg grade8 covector {} terms at denominator 1024, {} literal radical forward/back checks",form.len(),fw_checks);
 if a.len()==4{return;}
 let det:Value=serde_json::from_slice(&bind(&a[4],"526749d0732907081c0909aeeb6dccdfb833672f57683eb4f492b35e3f33f10b")).unwrap();
 let mut rows=B::<(u8,u8,u8,u16),Q>::new();let mut detect=[0;5];
 for x in det["literal_read"].as_array().unwrap(){let r=x[0].as_u64().unwrap()as u8;let u=x[1].as_u64().unwrap()as u8;let m=x[2].as_u64().unwrap()as u16;
 let c=Q::new(x[3].as_str().unwrap().parse().unwrap(),x[4].as_str().unwrap().parse().unwrap());detect[r as usize]+=1;
 for (&mask,&v) in &form{let (w,s)=word(mask);for ((d,n),b) in rack(&w,m,true){
   if d<4{continue}let k=d-4;
   assert_eq!(r+16-n.count_ones()as u8,5+2*k);
   *rows.entry((k,r,u,n)).or_insert(q(0))+=&c*q(v*b*s);
 }}
 }
 rows.retain(|_,v|*v!=q(0));println!("weighted requests {}, target counts {detect:?}; no lambda substitutions",rows.len());
 bind(&a[5],"8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796");
 let bc=Command::new("gzip").args(["-dc",&a[5]]).output().unwrap();assert!(bc.status.success());
 let ss:Value=serde_json::from_slice(&bc.stdout).unwrap();let mut sum=vec![q(0);5];let mut hits=[0;5];
 for x in ss["entries"].as_array().unwrap(){let k=x[0].as_u64().unwrap()as u8;if k>4{continue}
 let r=x[1].as_u64().unwrap()as u8;let u=x[2].as_u64().unwrap()as u8;let m=x[3].as_array().unwrap().iter().map(|i|1u16<<i.as_u64().unwrap()).sum();
 if let Some(c)=rows.get(&(k,r,u,m)){hits[k as usize]+=1;
 sum[k as usize]+=c*Q::new(x[4].to_string().parse::<BigInt>().unwrap(),x[5].to_string().parse().unwrap())/q(1024*16);}
 }
 let total:Q=sum.iter().cloned().sum();
 for k in 0..=4{println!("k={k} hits {} trace {}",hits[k],sum[k]);}
 println!("PURE EIGHT-LEFT invariant normalized trace {total}; coefficient on Omega {}",&total*q(2)/q(231));
}
