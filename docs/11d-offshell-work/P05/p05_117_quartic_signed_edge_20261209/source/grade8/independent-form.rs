use serde_json::Value;
use std::{fs,io::{BufRead,BufReader}};
const N:usize=256;
fn h(i:usize)->i64{if (i&5).count_ones()%2==0{1}else{-1}}
fn sign(a:u32)->i64{if a%2==0{1}else{-1}}
fn gcd(mut a:i64,mut b:i64)->i64{a=a.abs();b=b.abs();while b!=0 {(a,b)=(b,a%b)}a}
fn decom(u:u16)->(Vec<usize>,i64){
 let mut o=vec![];for i in 0..8{for j in [i,15-i]{if u&(1<<j)!=0{o.push(j)}}}
 let n=(0..o.len()).map(|i|(i+1..o.len()).filter(|&j|o[i]>o[j]).count()).sum::<usize>();
 (o,sign(n as u32))
}
fn action(w:&[usize],mut z:usize,mut c:i64)->Option<(usize,i64)>{
 let mut n=w.len();
 while n>0{
  let j=w[n-1];let k=j.min(15-j);let b=1<<k;
  if n>1 && w[n-2]==15-j{assert!(j>=8);c*=h(k)*if z&b==0{1}else{-1};n-=2;continue;}
  let occ=z&b!=0;
  if occ!=(j<8){return None}
  c*=sign((z&(b-1)).count_ones())*if j<8{2*h(k)}else{1};z^=b;n-=1;
 }
 Some((z,c))
}
fn red(n:i64,d:i64)->(i64,i64){let g=gcd(n,d);(n/g,d/g)}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let j:Value=serde_json::from_slice(&fs::read(&a[1]).unwrap()).unwrap();
 let(mut den,mut rows)=(1,vec![]);
 for s in j["sectors"].as_array().unwrap(){
  let d=s["dimension"].as_i64().unwrap();
  let weight=match d{44=>21,84=>-11,128=>0,_=>panic!()};
  if weight==0{continue;}
  for e in s["entries"].as_array().unwrap(){
   let k=e[0].as_u64().unwrap() as usize;let l=e[1].as_u64().unwrap() as usize;
   let p=e[2].as_str().unwrap().parse::<i64>().unwrap();let q=e[3].as_str().unwrap().parse::<i64>().unwrap();
   den=den/gcd(den,q)*q;rows.push((k,l,weight*p,q));
  }
 }
 let mut want=vec![0i64;N*N];for(k,l,p,q)in rows{want[k*N+l]+=p*(den/q);}
 assert_eq!([255,254,0,1].map(|x|want[x*N+x]/den),[21,0,21,0]);
 let norm:i64=(0..N).flat_map(|i|(0..N).map(move|j|(i,j))).map(|(i,j)|want[i*N+j]*want[j*N+i]).sum();
 assert_eq!(red(norm,256*den*den),(231,2));
 let mut decomps=vec![];let mut assoc=vec![0i64;65536];
 for w in 0..=u16::MAX{
  if w.count_ones()!=8{continue;}
  let (ls,sgn)=decom(w);
  let z:i64=(0..N).filter_map(|x|action(&ls,x,sgn).map(|(y,t)|t*want[x*N+y])).sum();
  assoc[w as usize]=z; if z!=0{decomps.push(w);}
 }
 let mut out=String::from("mask\tcoef_num\tcoef_den\ttrace_dual_num\ttrace_dual_den\n");let mut got=vec![0i64;N*N];let dd=den*256;
 for w in decomps{
  let t=assoc[w as usize];let hprod=(0..16).filter(|&i|w&(1<<i)!=0).map(|i|h(i.min(15-i))).product::<i64>();
  let z=assoc[w.reverse_bits() as usize]*hprod;assert_ne!(z,0);
  let c=red(z,dd);let p=red(t,dd);
  out+=&format!("{w}\t{}\t{}\t{}\t{}\n",c.0,c.1,p.0,p.1);
  let (ls,sgn)=decom(w);
  for x in 0..N{if let Some((y,v))=action(&ls,x,sgn){got[y*N+x]+=v*z;}}
 }
 assert_eq!(got,want.iter().map(|&q|256*q).collect::<Vec<_>>());
 fs::write(&a[3],&out).unwrap();
 let mut dk=[0;4];
 for l in BufReader::new(fs::File::open(&a[2]).unwrap()).lines().skip(1){
  let l=l.unwrap();let v:Vec<i64>=l.split('\t').map(|x|x.parse().unwrap()).collect();
  if v[0]!=0||v[1]!=0{continue}
  let w=v[4]as u16;if w.reverse_bits()!=w{continue}
  let d=decom(w);
  for (i,b) in [255,254,0,1].into_iter().enumerate(){
   let (c,z)=action(&d.0,b,d.1).unwrap();assert_eq!(c,b);dk[i]+=v[5]*z;
  }
 }
 assert_eq!(dk,[2048,1024,2048,1024]);
 println!("PASS {} pure grade8 coefficients, reconstruct all 65536 matrix entries; norm 231/2; Ω diagonal [21,0,21,0], K [2,1,2,1]",out.lines().count()-1);
}
