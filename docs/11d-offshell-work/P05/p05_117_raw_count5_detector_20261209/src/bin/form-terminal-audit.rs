use serde_json::{Value,json};
use sha2::{Sha256,Digest};
use std::{fs,path::Path,collections::{BTreeMap as M,HashMap}};
const P:i64=65521;const C:i64=41224;
fn f(x:i64)->i64{x.rem_euclid(P)}
fn sg(x:u32)->i64{1-2*i64::from(x%2)}
fn h(i:usize)->i64{sg((i&5).count_ones())}
fn fd(m:u16)->u8 {m as u8 ^ ((m>>8) as u8).reverse_bits()}
fn lo(m:u16,i:usize)->u32{(m&((1<<i)-1)).count_ones()}
fn pow(mut a:i64,mut n:u32)->i64{let mut x=1;while n>0{if n&1==1{x=f(x*a)}a=f(a*a);n>>=1;}x}
fn inv(a:i64)->i64{assert_ne!(f(a),0);pow(a,P as u32-2)}
fn g(i:usize,t:u8)->Option<i64>{let j=i.min(15-i);if (t>>j&1==1)!=(i<8){return None}Some(sg(lo(t as u16,j))*if i<8{2*h(i)}else{1})}
fn add<K:Ord+Copy>(b:&mut M<K,i64>,k:K,x:i64){let z=f(b.get(&k).copied().unwrap_or(0)+x);if z==0{b.remove(&k);}else{b.insert(k,z);}}
fn read(p:impl AsRef<Path>,h:&str)->Vec<u8>{let x=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&x)),h);x}
fn jread(p:impl AsRef<Path>,h:&str)->Value{serde_json::from_slice(&read(p,h)).unwrap()}
type Memo=HashMap<(u16,u8),i64>;
fn exterior(m:u16,t:u8,a:&mut Memo)->i64{
 if m==0{return 1}
 if let Some(&v)=a.get(&(m,t)){return v}
 let mut v=0;let mut masks=m;
 while masks!=0{let i=masks.trailing_zeros()as usize;masks&=masks-1;let n=m^(1<<i);if let Some(x)=g(i,t^fd(n)){v+=sg(lo(m,i))*x*exterior(n,t,a)}}
 let n=m.count_ones()as i64;assert_eq!(v%n,0);a.insert((m,t),v/n);v/n
}
type Vmemo=HashMap<(u16,u8,u32),i64>;
fn vacuum(m:u16,t0:u8,p:u32,a:&mut Vmemo)->i64{
 if m==0{return 1}if let Some(&v)=a.get(&(m,t0,p)){return v}
 let i=m.trailing_zeros()as usize;let j=15-i;let n=m^(1<<i);
 let v=if n>>j&1==1{-vacuum(n^(1<<j),t0,p,a)*sg(lo(n,j))*h(j)}else{0};
 let g=g(j,t0^fd(n)).unwrap_or(0);
 let z=f(v+C*g*sg((t0^fd(m)).count_ones()+p)*vacuum(n,t0,p,a)*h(j));a.insert((m,t0,p),z);z
}
fn rat(v:&Value)->i64{let n=v[0].as_str().unwrap().parse::<i64>().unwrap();let d=v[1].as_str().unwrap().parse::<i64>().unwrap();f(n*inv(d))}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert_eq!(a.len(),5);
 let dir=Path::new(&a[1]);let tt=Path::new(&a[2]);
 let result=jread(dir.join("ordinary.json"),"c1770ae4dc6e7dbdcef5a86b66430c1c51b3739dd5a624618dac8e9fee0eb6e4");
 let s=|k:&str|result[k].as_str().unwrap();
 let plan=jread(dir.join("plan.json"),s("plan_sha"));
 let freeze=jread(dir.join("frozen.json"),plan["frozen_sha"].as_str().unwrap());
 let trace=jread(&a[3],"4e1e4dda9f208781b979450eff1a2aaa428478130914d78d8e5234a6c9ea65fa");
 let bridge=jread(&a[4],"0f6d44b813af3732d85f8192c930a841551656a45b91cd51d738ba1c023425f9");
 assert_eq!(plan["polynomial_equivariance_controls"],83);
 let amp=plan["amp"].as_i64().unwrap();assert_eq!(result["amp"],amp);
 let mut m=Memo::new();let mut vm=Vmemo::new();
 let mut cache=M::<u8,M<(u16,u8),i64>>::new();
 let mut make=|t:u8|{
  let mut x=M::new();
  for mask in 1..=u16::MAX {let j=mask.count_ones();if j%2==0||j>7{continue}
   let mut c=f(exterior(mask.reverse_bits(),t,&mut m)*pow(2*C,j));
   if c==0{continue} c=f(c*pow(-inv(16),(j-1)/2)*sg(j*(j-1)/2));
   for i in 0..16{if mask>>i&1!=0{c=f(c*h(i))}}
   x.insert((mask,t^fd(mask)),c);
  }
  x
 };
 let top=make(192);cache.insert(192,top.clone());
 let mut literal=M::new();for p in freeze["grades"].as_array().unwrap(){
  let g=p["grade"].as_i64().unwrap();
  let b=read(dir.join(format!("frozen-j{g}.tsv")),p["frozen_sha"].as_str().unwrap());
  for l in std::str::from_utf8(&b).unwrap().lines(){let [e,k,w,d,x]:[i64;5]=l.split_whitespace().map(|s|s.parse().unwrap()).collect::<Vec<_>>().try_into().unwrap();
   assert_eq!((k as u16).count_ones(),g as u32);assert_eq!(d,-1);assert!([1,-1].contains(&e));
   assert!(literal.insert((e,k as u16,w as u8),x).is_none());
  }
 }
 assert_eq!(literal.len(),2*top.len());for ((k,w),x)in top{assert_eq!(literal[&(1,k,w)],f(amp*x));assert_eq!(literal[&(-1,k,w)],f(amp*x));}
 let left:Vec<_>=bridge["rows"].as_array().unwrap().iter().filter(|v|v["dimension"]==84).collect();assert_eq!(left.len(),84);
 let mut nodes=vec![];
 for (i,v) in left.iter().enumerate(){let mut node=M::new();
  for x in v["left_vector"].as_array().unwrap(){let w=x[0].as_u64().unwrap()as u8;let y=rat(&x[1]);
    for (&k,&d)in cache.entry(w).or_insert_with(||make(w)).iter(){add(&mut node,k,f(amp*y)*d);}
  }
  assert_eq!(plan["source_node_sizes"][i],2*node.len());nodes.push(node);
 }
 let target=trace["targets"].as_array().unwrap().iter().find(|v|v["dimension"]==84).unwrap();
 let mut bank=M::new();let mut count=0;
 for l in target["raw_leaf_terms"].as_array().unwrap(){
  let i=l[0].as_u64().unwrap()as usize;let j=l[1].as_u64().unwrap()as usize;let t=l[2].as_u64().unwrap()as u8;let z=l[5].as_i64().unwrap();
  let a=&trace["detector_frame"][j];let r=a[0].as_u64().unwrap()as u8;let u=a[1].as_u64().unwrap()as u8;let dual=a[2].as_u64().unwrap()as u16;
  assert_eq!(u32::from(r)+16-dual.count_ones(),5);
  for (&(mask,w),&c)in &nodes[i]{let p=t^fd(mask);let y=exterior(mask,p,&mut m);if y==0{continue}
   let t0=p^fd(dual);let v=vacuum(dual,t0,u.count_ones()%2,&mut vm);if v==0{continue}
   let weight=f(f(z*c)*f(v*f(y*pow(2*C,mask.count_ones()))));add(&mut bank,(r,t0,u,w),weight);count+=1;
  }
 }
 assert_eq!(plan["nonzero_leaf_contributions"],count);
 let b:Vec<[i64;5]>=serde_json::from_value(jread(dir.join("bank.json"),s("bank_sha"))).unwrap();
 assert_eq!(b,bank.into_iter().map(|((r,t,u,w),x)|[r as i64,t as i64,u as i64,w as i64,x]).collect::<Vec<_>>());
 let tr=jread(tt.join("receipt.json"),s("reuse_receipt_sha"));assert_eq!(tr["terms_sha"],s("reuse_terms_sha"));
 let terms:Vec<[i64;7]>=serde_json::from_value(jread(tt.join("terms.json"),s("reuse_terms_sha"))).unwrap();
 assert_eq!(terms.len(),776);assert_eq!(b.len(),776);
 let mut sum=0;let mut ts=0;let ratio=result["first_ratio"].as_i64().unwrap();
 for (x,y) in b.iter().zip(terms){assert_eq!(x[..4],y[..4]);assert_eq!(x[4],f(ratio*y[4]));assert_eq!(y[6],f(y[4]*y[5]));ts=f(ts+y[6]);sum=f(sum+x[4]*y[5]);}
 assert_eq!(sum,17468);assert_eq!(ts,64956);assert_eq!(sum,f(ts*ratio));
 println!("{}",json!({"schema":"p05-181545-ordinary-independent-source-and-proof-v1","source_plan_sha":s("plan_sha"),"bank_sha":s("bank_sha"),"receipt_sha":"c1770ae4dc6e7dbdcef5a86b66430c1c51b3739dd5a624618dac8e9fee0eb6e4","all_descendant_source_nodes":nodes.len(),"literal_mark_slots":literal.len(),"unique_vacuum_core_keys":b.len(),"nonzero_weighted_leaves":count,"ratio_to_tt":ratio,"signed":sum,"canonical_unit_amplitude_residue":f(sum*inv(amp)),"physical_reads":0,"scope":"source-only recurrence and comparison to TT stored raw values; exact regularity remains separate"}));
}
