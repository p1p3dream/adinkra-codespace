use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use num_traits::Zero;
use num_integer::Integer;
use serde_json::{Value,json};
use sha2::{Sha256,Digest};
use std::{fs,collections::{BTreeMap,HashSet}};
fn sha(x:&[u8])->String{format!("{:x}",Sha256::digest(x))}
fn pin(p:&str,e:&str)->Vec<u8>{let x=fs::read(p).unwrap();assert_eq!(sha(&x),e);x}
fn val(j:&Value)->usize{j.as_u64().unwrap() as usize}
fn frac(n:&Value,d:&Value)->Q{
 let n=n.as_str().unwrap().parse::<Z>().unwrap();
 let d=d.as_str().unwrap().parse::<Z>().unwrap();assert!(d>Z::zero());assert_eq!(n.gcd(&d),Z::from(1));
 Q::new(n,d)
}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert_eq!(a.len(),6);let selected=a[5].parse::<usize>().unwrap();assert_eq!(selected,0);
 let roster_hash=&a[2];let roster=pin(&a[1],roster_hash);let weights=pin(&a[3],&a[4]);
 let mut r=BTreeMap::new();
 for l in std::str::from_utf8(&roster).unwrap().lines(){
  let x=l.split('\t').map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>();
  assert_eq!(x.len(),12);assert!(x[0]>=0);assert!((1..16).contains(&x[11]));
  assert!(r.insert(x[0] as usize,(x[10],x[11] as usize)).is_none());
 }
 let mut w=BTreeMap::new();
 for l in std::str::from_utf8(&weights).unwrap().lines(){
  let x=l.split('\t').collect::<Vec<_>>();assert_eq!(x.len(),4);
  let id=x[0].parse::<usize>().unwrap();let n=x[1].parse::<usize>().unwrap();
  assert!(n<4 && r[&id].1>>n&1!=0);
  let wt=Q::new(x[2].parse().unwrap(),x[3].parse().unwrap());assert!(!wt.is_zero());
  assert!(w.insert((id,n),wt).is_none());
 }
 assert_eq!(w.len(),r.values().map(|(_,m)|m.count_ones() as usize).sum::<usize>());
 r.retain(|_,v|v.1>>selected&1!=0);
 let e0:Value=serde_json::from_slice(&pin("prior-e0-k6.json","05b7fa0c2b44f068875519170640d12cd54930a57f50cf19585d36c521d7a4f4")).unwrap();
 let e124:Value=serde_json::from_slice(&pin("prior-node124.json","cf55790c1a135023a2b27c4d6d03be36dcca8d7daec3be3dda89d9156f6d4f61")).unwrap();
 let mut sums=[Q::zero(),Q::zero(),Q::zero(),Q::zero()];
 let mut count=0;let mut earliest=vec![];
 let mut hh=Sha256::new();
 for (&id,&(q,mask)) in &r{
  let mut local=[Q::zero(),Q::zero(),Q::zero(),Q::zero()];
  let mut complete=true;
  for rt in 0..5{
   let base=format!("nodes/{id}/{rt}");
   let p=format!("{base}/plan-{roster_hash}.json");
   let x=match fs::read(&p){Ok(x)=>x,Err(_)=>{complete=false;earliest.push(format!("{id}:{rt} plan"));continue;}};
   hh.update(format!("{id}|{rt}|{}\n",sha(&x)));
   let j:Value=serde_json::from_slice(&x).unwrap();assert_eq!(j["node"],id);assert_eq!(j["rt"],rt);assert_eq!(j["q"],q);
   let mut seen=HashSet::new();
   for z in j["leaves"].as_array().unwrap(){
    let [n,k,h,rrt,rx,i,jj]:[usize;7]=z.as_array().unwrap().iter().map(val).collect::<Vec<_>>().try_into().unwrap();
    assert_eq!(rrt,rt);if n!=selected{continue;}assert!(n<4&&mask>>n&1!=0&&seen.insert(z.to_string()));
    assert!(!(id==0&&n==0&&k==6));assert!(!(id==124&&(n,k,h,rt,rx,i,jj)==(0,2,6,0,2,2,0)));
    let key=format!("n{n}-k{k}-h{h}-r{rx}-i{i}-j{jj}.json");
    let x=match fs::read(format!("{base}/{key}")){Ok(x)=>x,Err(_)=>{complete=false;earliest.push(format!("{id}:{rt}:{key}"));continue;}};
    let v:Value=serde_json::from_slice(&x).unwrap();assert_eq!(v["node"],id);assert_eq!(v["q"],q);assert_eq!(v["normal_slot"],*z);
    local[n]+=frac(&v["num"],&v["den"]);count+=1;hh.update(format!("{id}|{rt}|{key}|{}\n",sha(&x)));
   }
  }
  let _=complete;
  if selected==0&&id==0&&mask&1!=0{for x in e0["bins"].as_array().unwrap(){local[0]+=frac(&x[3],&x[4]);}}
  if selected==0&&id==124&&mask&1!=0{local[0]+=frac(&e124["num"],&e124["den"]);}
  for n in selected..=selected{if let Some(w)=w.get(&(id,n)){sums[n]+=&local[n]*w;}}
 }
 
 let sum:Q=sums.iter().sum();let ans=&sum/Q::from_integer(Z::from(7));
 let exact:Q="275058326530752566324213630615672239/1088225021630644785657245879504640".parse().unwrap();
 let residual=exact-&sum;
 println!("{}",json!({"complete":earliest.is_empty(),"expected_residual_from_independent_spectral":residual.to_string(),"missing":earliest,"scope":"Read-only actual partial moment plus regression residual, not a replacement of missing baseline receipts","matched_receipts":count,"trace_k_orders":sums.map(|x|x.to_string()),"trace_k":sum.to_string(),"normal":selected,"sites":r.len(),"component_of_b6":ans.to_string(),"receipt_chain":format!("{:x}",hh.finalize())}));
}
