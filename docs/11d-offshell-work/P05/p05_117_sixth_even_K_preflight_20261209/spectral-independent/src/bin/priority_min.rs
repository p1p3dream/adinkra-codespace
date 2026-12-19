use std::{fs,collections::BTreeMap};use num_bigint::BigInt as Z;use num_rational::BigRational as Q;use num_traits::Zero;use serde_json::{Value as V,json};use sha2::{Sha256,Digest};
fn q(a:i64,b:i64)->Q{Q::new(a.into(),b.into())}
fn z(v:&V)->Z{v.as_str().unwrap().parse().unwrap()}
fn integers(l:&str)->Vec<i64>{l.split_whitespace().map(|t|t.parse().unwrap()).collect()}
fn v(x:&V)->Vec<i64>{x.as_array().unwrap().iter().map(|x|x.as_i64().unwrap()).collect()}
fn pin(p:&str)->(String,String){let s=fs::read_to_string(p).unwrap();let h=format!("{:x}",Sha256::digest(s.as_bytes()));(s,h)}
type XP=[u8;7];
fn exp(i:usize,d:u8,e:&mut XP,all:&mut Vec<XP>){
 if i==6{e[i]=d;let t=|k:usize|e[1+2*k] as i32-e[2+2*k] as i32;if t(0)==t(1)&&t(1)==t(2){all.push(*e);}return;}
 for n in 0..=d{e[i]=n;exp(i+1,d-n,e,all);}
}
fn columns(d:usize)->Vec<(usize,usize,XP)>{let mut h=vec![];
for m in 0..=2{let mut all=vec![];exp(0,2*m as u8,&mut[0;7],&mut all);for e in all{for i in 0..=d-m{h.push((i,d-m-i,e));}}}
h}
fn seven(e:&XP)->Q{
 if e[0]%2!=0{return q(0,1);}
 let mut m=q(1,1);
 for j in 0..e[0]/2{m*=q(1+2*i64::from(j),1);}
 for j in 0..3{let b=e[1+2*j];if b!=e[2+2*j]{return q(0,1);}for k in 1..=b{m*=q(2*i64::from(k),1);}}
 for j in 0..e.iter().copied().sum::<u8>()/2{m/=q(7+2*i64::from(j),1);}
 m
}
fn moment((i,j,e):&(usize,usize,XP),d:usize)->Q{
 let m=e.iter().copied().sum::<u8>()/2;let mut w=q((-2i64).pow(d as u32),1)*seven(e);
 for t in 0..*i{w*=q(t as i64+1,1);}
 for t in 0..(*j+m as usize){w*=q(7+2*t as i64,2);}
 for t in 0..d{w/=q(9+2*t as i64,2);}w
}
fn evaluate((i,j,e):&(usize,usize,XP),q2:i64,q7:i64,z:&[i64;7])->Q{
 q(q2.pow(*i as u32)*q7.pow(*j as u32)*z.iter().zip(e).map(|(x,&u)|x.pow(u as u32)).product::<i64>(),1)
}
use std::collections::BTreeSet;
use num_integer::Integer;
const ROSTER:&str="7083b2776fe41a554eb3b1bde6ba32995d770ff683aa22a2cd3fe7b173729c48";
const WEIGHTS:&str="44cd00e8e1bc9749bd5c9e0a6291e520aeaa19626fc3fde4b1c8f69c6ad96080";
const E0:&str="05b7fa0c2b44f068875519170640d12cd54930a57f50cf19585d36c521d7a4f4";
const E124:&str="cf55790c1a135023a2b27c4d6d03be36dcca8d7daec3be3dda89d9156f6d4f61";
type Key=[usize;7];
#[derive(Clone)]struct Obs{value:Q, pins:Vec<(String,String)>,nonzero:Option<Q>}
fn sha(x:&str)->String{format!("{:x}",Sha256::digest(x.as_bytes()))}
fn sealed(p:&str,h:&str)->V{let (x,j)=pin(p);assert_eq!(h,j);serde_json::from_str(&x).unwrap()}
fn frac(n:&V,d:&V)->Q{let n=z(n);let d=z(d);assert!(d>Z::from(0));assert_eq!(n.gcd(&d),Z::from(1));Q::new(n,d)}
fn nchoose(n:i64,k:usize)->i64{(0..k).fold((1,1),|(a,b),i|(a*(n-i as i64), b*(i as i64+1))).0/(1..=k as i64).product::<i64>()}
fn lc0(a:usize,b:usize,i:usize,j:usize,r:i64,c:i64,d:i64,q:i64)->i64{
 let mut v=0;for l in 0..=(a-i).min(b-j){let x=a-i-l;let y=b-j-l;
  if y>(4-r-j as i64)as usize{continue;}
  v += nchoose(4-r-j as i64,l)*nchoose(r-i as i64-l as i64,x)*nchoose(4-r-j as i64-l as i64,y)*c.pow(x as u32)*(-d).pow(y as u32)*(-q).pow(l as u32);
 } v
}
fn expected(id:usize,rt:usize,w:&[i64],q:i64,mask:usize)->BTreeSet<Key>{
 let c=w[1]+w[2];let d=2*(w[2]-w[1]);let mut out=BTreeSet::new();
 for n in 0..4{if mask>>n&1==0{continue;}
 for k in 0..=6-n{if(id,n,k)==(0,0,6){continue;}for h in 0..=8-2*n{for r in 0..5usize{
 let tw=rt as i64-r as i64+(2*k+4+h)as i64;if tw%2!=0{continue;}
 let t=tw/2;let u=(4+h)as i64-t;let ax=(6+k-n)as i64-t;let ay=(6-k-n)as i64-u;
 if t<0||u<0||ax<0||ay<0||ax>r as i64||ay>4-r as i64{continue;}
 for i in 0..=ax as usize{for j in 0..=ay as usize{if id==124&&[n,k,h,rt,r,i,j]==[0,2,6,0,2,2,0]{continue;}
 if lc0(ax as usize,ay as usize,i,j,r as i64,c,d,q-c*d)!=0{assert!(out.insert([n,k,h,rt,r,i,j]));}
 }}
 }}}}out
}
fn solve(data:&[(usize,Vec<Q>,Obs)],m:&[Q])->V{
 let d=m.len();let n=data.len();let mut piv=vec![None::<(Vec<Q>,Vec<Q>)>;d];let mut rank=0;
 for (i,(_,z,_)) in data.iter().enumerate(){let mut a=z.clone();let mut c=vec![q(0,1);n];c[i]=q(1,1);
 for j in 0..d{let t=a[j].clone();if t.is_zero(){continue;}
 if let Some((x,y))=&piv[j]{for k in j..d{a[k]-=&t*&x[k];}for k in 0..n{c[k]-=&t*&y[k];}}
 else{for k in j..d{a[k]/=&t;}for q in &mut c{*q/=&t;}piv[j]=Some((a,c));rank+=1;break;}
 }}
 let mut dst=m.to_vec();let mut comb=vec![q(0,1);n];let mut bad=vec![];
 for j in 0..d{if dst[j].is_zero(){continue;}let f=dst[j].clone();if let Some((a,c))=&piv[j]{
 for k in j..d{dst[k]-=&f*&a[k];}for k in 0..n{comb[k]+=&f*&c[k];}}
 else{bad.push(j);}}
 if !bad.is_empty(){return json!({"complete":false,"sites":n,"rank":rank,"columns":d,"missing_moment_pivots":bad});}
 for (i,t) in m.iter().enumerate(){let z:Q=data.iter().zip(&comb).map(|((_,a,_),c)|c*&a[i]).sum();assert_eq!(z,*t);}
 let total:Q=data.iter().zip(&comb).map(|((_,_,v),w)|&v.value*w).sum();
 let wt=data.iter().zip(&comb).filter(|(_,c)|!c.is_zero()).map(|((id,_,a),c)|json!([id,c.to_string(),a.value.to_string(),a.pins])).collect::<Vec<_>>();
 let mutation=data.iter().zip(&comb).find_map(|((_,_,a),w)|a.nonzero.as_ref().and_then(|x|if w.is_zero(){None}else{Some(w*x)}));
 if let Some(t)=&mutation{assert!(!t.is_zero());assert_ne!(&total-t,total);assert_ne!(&total-q(2,1)*t,total);}
 json!({"complete":true,"sites":n,"rank":rank,"columns":d,"weights":wt,"trace":total.to_string(),"omission_sign_control":mutation.is_some()})
}
fn support_leaf(key:Key)->(usize,usize,usize,Vec<i64>){
 let [n,k,h,rt,r,i,j]=key;
 let down=(rt as i64-r as i64+(2*k+4+h)as i64)/2;let up=(4+h)as i64-down;
 let ax=((6+k-n)as i64-down)as usize;let ay=((6-k-n)as i64-up)as usize;
 let (x,y)=(ax-i,ay-j);let small=x.min(y);let delta=x.abs_diff(y);
 let b=(0..=small).map(|l|nchoose(4-r as i64-j as i64,l)*nchoose(r as i64-i as i64-l as i64,x-l)*nchoose(4-r as i64-j as i64-l as i64,y-l)).collect::<Vec<_>>();
 assert!(b.iter().any(|&x|x!=0));(delta,small,i+j,b)
}
fn main(){
 let av:Vec<_>=std::env::args().collect();let root=&av[1];
 let (ro,rs)=pin(&format!("{root}/K-roster.tsv"));assert_eq!(rs,ROSTER);
 sealed(&format!("{root}/prior-e0-k6.json"),E0);
 let e124=sealed(&format!("{root}/prior-node124.json"),E124);let p124=frac(&e124["num"],&e124["den"]);
 let mut shape=BTreeMap::new();
 let mut results=BTreeMap::<Key,BTreeMap<usize,Option<(Q,String)>>>::new();let mut leaves=0;let mut holes=0;
 for l in ro.lines(){
 let r=integers(l);assert_eq!(r.len(),12);let id=r[0]as usize;let w=&r[1..10];let qv=r[10];let mask=r[11]as usize;
 let qq=[1,-2,2,-2,2,-2,2,-2,2];assert_eq!(w.iter().zip(qq).map(|(x,q)|q*x*x).sum::<i64>(),qv);
 let q2=2*(w[2]*w[2]-w[1]*w[1]);let mut z7=[0;7];z7[0]=w[0];for j in 0..3{z7[1+2*j]=w[3+2*j]+w[4+2*j];z7[2+2*j]=2*(w[4+2*j]-w[3+2*j]);}
 assert_eq!(qv-q2,z7[0]*z7[0]+(0..3).map(|j|z7[1+2*j]*z7[2+2*j]).sum::<i64>());assert!(shape.insert(id,(q2,qv-q2,z7,mask)).is_none());
 for rt in 0..5{
 let pre=format!("nodes/{id}/{rt}");let f=format!("{pre}/plan-{ROSTER}.json");
 let exp=expected(id,rt,w,qv,mask);
 if let Ok(txt)=fs::read_to_string(format!("{root}/{f}")){
 let a:V=serde_json::from_str(&txt).unwrap();assert_eq!(a["node"],id);assert_eq!(a["rt"],rt);assert_eq!(a["q"],qv);
 let stored=a["leaves"].as_array().unwrap().iter().map(|x|<Key>::try_from(v(x).into_iter().map(|x|x as usize).collect::<Vec<_>>()).unwrap()).collect::<BTreeSet<_>>();
 assert_eq!(stored.len(),a["leaves"].as_array().unwrap().len());assert_eq!(stored,exp);}
 for key in exp{let [n,k,h,_,r,i,j]=key;
 let f=format!("{pre}/n{n}-k{k}-h{h}-r{r}-i{i}-j{j}.json");
 let val=if let Ok(t)=fs::read_to_string(format!("{root}/{f}")){
 let y:V=serde_json::from_str(&t).unwrap();assert_eq!(y["node"],id);assert_eq!(y["q"],qv);assert_eq!(y["normal_slot"],json!(key));leaves+=1;
 Some((frac(&y["num"],&y["den"]),sha(&t)))
 }else{holes+=1;None};assert!(results.entry(key).or_default().insert(id,val).is_none());}
 if id==0{for k in expected(999,rt,w,qv,mask){if k[0]==0&&k[1]==6{assert!(results.entry(k).or_default().insert(0,None).is_none());}}}
 if id==124&&rt==0{assert!(results.entry([0,2,6,0,2,2,0]).or_default().insert(124,Some((p124.clone(),E124.into()))).is_none());}
 }}
 let mut by_id=BTreeMap::<usize,BTreeSet<Key>>::new();let mut mask_cache=BTreeMap::<(usize,bool,usize,usize,usize,Vec<i64>,Vec<usize>),V>::new();
 let mut rows=vec![];let mut vals=[();4].map(|_|q(0,1));let mut obstructed=[0usize;4];let mut complete=[0usize;4];let mut physical_pins=BTreeSet::new();let mut mutation=[false;4];
 let nil=Obs{value:q(0,1),pins:vec![],nonzero:None};
 for (key,input) in results{let [n,_,_,rt,_,_,_]=key;if n!=1{continue;}let grade=rt>=3;
 let absent=input.iter().filter(|(_,v)|v.is_none()).map(|(i,_)|*i).collect::<Vec<_>>();
 let (delta,small,min_last,factor)=support_leaf(key);if delta+small>5-n{assert!(input.values().flatten().all(|(v,_)|v.is_zero()),"first-plane overcharge not structurally zero {key:?}");complete[n]+=1;rows.push(json!({"key":key,"complete":true,"trace":"0","torus_overcharge_zero":true}));continue;}let ans=mask_cache.entry((n,grade,delta,small,min_last,factor.clone(),absent.clone())).or_insert_with(||{
 let deg=5-n;let d=deg-delta-small;let cap=if grade{1}else{2};let mut b=vec![];for m in 0..=cap.min(d){let mut neutral=vec![];exp(0,2*m as u8,&mut[0;7],&mut neutral);for e in neutral{for i in 0..=d-m{let j=d-m-i;if m+j>=(min_last+1)/2{b.push((i,j,e));}}}}
 let m=b.iter().map(|&(i,j,e)|factor.iter().enumerate().map(|(l,&f)|q(f,1)*moment(&(i+delta+small-l,j+l,e),deg)).sum()).collect::<Vec<_>>();
let mut ids=shape.iter().filter(|(_,s)|s.3>>n&1!=0).collect::<Vec<_>>();
ids.sort_by_key(|(&id,_)|(absent.binary_search(&id).is_ok(),id));
let data=ids.into_iter().map(|(&i,(q2,q7,z7,_))|(i,b.iter().map(|&(i,j,e)|factor.iter().enumerate().map(|(l,&f)|q(f,1)*evaluate(&(i+delta+small-l,j+l,e),*q2,*q7,z7)).sum()).collect(),nil.clone())).collect::<Vec<_>>();
let focus=[327,328,348,350];let mut masks=(0..16u32).collect::<Vec<_>>();masks.sort_by_key(|m|(m.count_ones(),*m));
for mk in masks{let cut:Vec<_>=data.iter().filter(|(i,_,_)|absent.binary_search(i).is_err()||focus.iter().enumerate().any(|(k,a)|i==a&&mk>>k&1!=0)).cloned().collect();
let ans=solve(&cut,&m);if ans["complete"]==true{return ans;}}
solve(&data,&m)

 });
 if ans["complete"]!=true{rows.push(json!({"key":key,"complete":false,"rank":ans["rank"],"columns":ans["columns"],"blocking_pivots":ans["missing_moment_pivots"],"not_sealed":absent}));obstructed[n]+=1;continue;}
 let mut t=q(0,1);let mut pins=vec![];
 for record in ans["weights"].as_array().unwrap(){
 let id=record[0].as_u64().unwrap() as usize;if absent.binary_search(&id).is_ok(){by_id.entry(id).or_default().insert(key);continue;}let w=record[1].as_str().unwrap().parse::<Q>().unwrap();assert!(!w.is_zero());
 if let Some(slot)=input.get(&id){let (v,h)=slot.as_ref().unwrap();let s=&w*v;t+=&s;physical_pins.insert(h.clone());pins.push(json!([id,w.to_string(),h]));
 if !mutation[n]&&!s.is_zero(){assert_ne!(&t-&s,t);assert_ne!(&t-q(2,1)*s,t);mutation[n]=true;}
 }}
 vals[n]+=&t;complete[n]+=1;rows.push(json!({"key":key,"complete":true,"trace":t.to_string(),"physical_terms":pins,"spectral_weights":ans["weights"].as_array().unwrap().iter().map(|x|json!([x[0],x[1]])).collect::<Vec<_>>()}));
 }
 let list=by_id.iter().map(|(id,k)|json!([id,k.len(),k])).collect::<Vec<_>>();
 println!("{}",json!({"scope":"unmeasured advisory only, priority typed degree-eight plan","by_id":list,"pending_typed":by_id.values().map(BTreeSet::len).sum::<usize>(),"masks":mask_cache.len()}));
}
