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
fn main(){
 let av:Vec<_>=std::env::args().collect();let root=&av[1];
 let (ro,rs)=pin(&format!("{root}/K-roster.tsv"));assert_eq!(rs,ROSTER);let (_,ws)=pin(&format!("{root}/K-weights.tsv"));assert_eq!(ws,WEIGHTS);
 let e0=sealed(&format!("{root}/prior-e0-k6.json"),E0);let p0:Q=e0["bins"].as_array().unwrap().iter().map(|x|frac(&x[3],&x[4])).sum();
 let e124=sealed(&format!("{root}/prior-node124.json"),E124);let p124=frac(&e124["num"],&e124["den"]);
 let mut shape=BTreeMap::new();let mut vals=BTreeMap::<(usize,usize,usize,usize),Obs>::new();let mut seen=0;let mut missing=0;
 for l in ro.lines(){let r=integers(l);assert_eq!(r.len(),12);let id=r[0] as usize;let w=&r[1..10];let qv=r[10];let mask=r[11] as usize;
 let qq=[1,-2,2,-2,2,-2,2,-2,2];assert_eq!(w.iter().zip(qq).map(|(x,q)|q*x*x).sum::<i64>(),qv);
 let q2=2*(w[2]*w[2]-w[1]*w[1]);let mut z7=[0;7];z7[0]=w[0];for j in 0..3{z7[1+2*j]=w[3+2*j]+w[4+2*j];z7[2+2*j]=2*(w[4+2*j]-w[3+2*j]);}
 assert_eq!(qv-q2,z7[0]*z7[0]+(0..3).map(|j|z7[1+2*j]*z7[2+2*j]).sum::<i64>());assert!(shape.insert(id,(q2,qv-q2,z7,mask)).is_none());
 for rt in 0..5{
 let pre=format!("nodes/{id}/{rt}");let f=format!("{pre}/plan-{ROSTER}.json");let Ok(txt)=fs::read_to_string(format!("{root}/{f}"))else{continue;};let pp=sha(&txt);
 let a:V=serde_json::from_str(&txt).unwrap();assert_eq!(a["node"],id);assert_eq!(a["rt"],rt);assert_eq!(a["q"],qv);
 let stored=a["leaves"].as_array().unwrap().iter().map(|x|<Key>::try_from(v(x).into_iter().map(|x|x as usize).collect::<Vec<_>>()).unwrap()).collect::<BTreeSet<_>>();
 assert_eq!(stored.len(),a["leaves"].as_array().unwrap().len());
 let exp=expected(id,rt,w,qv,mask);assert_eq!(stored,exp,"independent roster mismatch at {id} {rt}");
 let mut m=BTreeMap::<(usize,usize),Obs>::new();let mut holes=BTreeSet::new();
 for [n,k,h,rrt,r,i,j] in exp{
 let p=format!("{pre}/n{n}-k{k}-h{h}-r{r}-i{i}-j{j}.json");let Ok(t)=fs::read_to_string(format!("{root}/{p}"))else{holes.insert((n,k));missing+=1;continue;};seen+=1;
 let v:V=serde_json::from_str(&t).unwrap();assert_eq!(v["node"],id);assert_eq!(v["q"],qv);assert_eq!(v["normal_slot"],json!([n,k,h,rrt,r,i,j]));
 let x=frac(&v["num"],&v["den"]);let ob=m.entry((n,k)).or_insert_with(||Obs{value:q(0,1),pins:vec![(f.clone(),pp.clone())],nonzero:None});
 ob.value+=&x;if ob.nonzero.is_none()&&!x.is_zero(){ob.nonzero=Some(x);}
 ob.pins.push((p,sha(&t)));
 }
 if id==124&&rt==0&&mask&1!=0{let ob=m.entry((0,2)).or_insert_with(||Obs{value:q(0,1),pins:vec![(f.clone(),pp.clone())],nonzero:None});
 ob.value+=&p124;if ob.nonzero.is_none()&&!p124.is_zero(){ob.nonzero=Some(p124.clone());}ob.pins.push(("prior-node124.json".into(),E124.into()));}
 for n in 0..4{if mask>>n&1==0{continue;}for k in 0..=6-n{if id==0&&n==0&&k==6{continue;}if holes.contains(&(n,k)){continue;}
 let o=m.remove(&(n,k)).unwrap_or(Obs{value:q(0,1),pins:vec![(f.clone(),pp.clone())],nonzero:None});assert!(vals.insert((n,k,rt,id),o).is_none());
 }}
 }}
 let mut results=vec![];let mut total=q(0,1);let mut all=true;
 for n in 0..4{let deg=5-n;let b=columns(deg);let m=b.iter().map(|x|moment(x,deg)).collect::<Vec<_>>();
 let row=|id:usize|{let (q2,q7,z,_)=shape[&id];b.iter().map(|x|evaluate(x,q2,q7,&z)).collect::<Vec<_>>()};
 let aggregate=|wanted:&[(usize,usize)]|->Vec<(usize,Vec<Q>,Obs)>{
 let mut data=vec![];for (&id,&(_,_,_,mask)) in &shape{if mask>>n&1==0{continue;}
 let mut out=Obs{value:q(0,1),pins:vec![],nonzero:None};let mut okay=true;let mut old=false;
 for &(k,rt) in wanted{if id==0&&n==0&&k==6{old=true;continue;}
 if let Some(x)=vals.get(&(n,k,rt,id)){out.value+=&x.value;out.pins.extend(x.pins.iter().cloned());if out.nonzero.is_none(){out.nonzero=x.nonzero.clone();}}else{okay=false;break;}}
 if old{if (0..5).all(|r|wanted.contains(&(6,r))){out.value+=&p0;out.pins.push(("prior-e0-k6.json".into(),E0.into()));}else{okay=false;}}
 if okay{out.pins.sort_unstable();out.pins.dedup();data.push((id,row(id),out));}}
 data};
 let need=(0..=6-n).flat_map(|k|(0..5).map(move|r|(k,r))).collect::<Vec<_>>();
 let a=solve(&aggregate(&need),&m);
 if a["complete"]==true{total+=a["trace"].as_str().unwrap().parse::<Q>().unwrap();results.push(json!({"n":n,"whole":a}));continue;}
 let mut parts=vec![];let mut t=q(0,1);let mut good=true;
 for k in 0..=6-n{let range=(0..5).map(|r|(k,r)).collect::<Vec<_>>();let z=solve(&aggregate(&range),&m);
 if z["complete"]==true{t+=z["trace"].as_str().unwrap().parse::<Q>().unwrap();parts.push(json!({"k":k,"all_rt":z}));continue;}
 let mut rs=vec![];for r in 0..5{let mut obs=aggregate(&[(k,r)]);let mm=if r>=3{let cols=(0..b.len()).filter(|&i|b[i].2.iter().sum::<u8>()<=2).collect::<Vec<_>>();for (_,row,_) in &mut obs{*row=cols.iter().map(|&i|row[i].clone()).collect();}cols.iter().map(|&i|m[i].clone()).collect::<Vec<_>>()}else{m.clone()};let a=solve(&obs,&mm);if a["complete"]==true{t+=a["trace"].as_str().unwrap().parse::<Q>().unwrap();}else{good=false;}rs.push(a);}
 parts.push(json!({"k":k,"all_rt":z,"separate_rt":rs}));}
 if good{total+=&t;}else{all=false;}
 results.push(json!({"n":n,"whole":a,"parts":parts,"weighted_parts_complete":good,"known_subtotal":t.to_string()}));
 }
 println!("{}",json!({"complete":all,"trace_k":all.then(||total.to_string()),"b6":all.then(||(total/q(7,1)).to_string()),"roster_sha":rs,"weights_sha":ws,"leaves_verified":seen,"leaves_missing":missing,"normal_slots":results,"new_physical_reads":false}));
}
