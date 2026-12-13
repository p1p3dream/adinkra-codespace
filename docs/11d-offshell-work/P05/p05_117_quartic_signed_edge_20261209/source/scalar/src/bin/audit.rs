use num_bigint::BigInt as Z;
use num_rational::BigRational as R;
use num_traits::{Zero,One};
use std::{fs,collections::BTreeSet};
const P:i64=65521;
fn inv(x:i64)->i64{let(mut a,mut b,mut t)=(x,P-2,1);while b!=0{if b%2==1{t=t*a%P}a=a*a%P;b/=2;}t}
fn exps(ix:usize,d:u8,e:&mut[u8;9],all:&mut Vec<[u8;9]>){
 if ix==8{e[ix]=d; let delta=|k:usize|e[1+2*k] as i32-e[2+2*k] as i32;if delta(0)==0 && delta(1)==delta(2)&&delta(1)==delta(3){all.push(*e)}return}
 for k in 0..=d{e[ix]=k;exps(ix+1,d-k,e,all);}
}
fn main(){let a:Vec<_>=std::env::args().collect();let d=a[1].parse::<u8>().unwrap();assert!(d==8||d==6);let s=fs::read_to_string(&a[2]).unwrap();
 let old:BTreeSet<usize>=fs::read_to_string(&a[3]).unwrap().split_whitespace().map(|x|x.parse().unwrap()).collect();
 let mut e=vec![];exps(0,d,&mut[0u8;9],&mut e);
 let mut grid=vec![];let mut raw=vec![];
 for t in s.lines().skip(usize::from(d==6)){let t=t.split_whitespace().map(|x|x.parse::<i64>().unwrap()).collect::<Vec<_>>();let j=usize::from(d==6);
 let v=&t[j..j+9];let mut h=[0i64;9]; h[0]=v[0];for k in 0..4{h[1+2*k]=v[1+2*k]+v[2+2*k];h[2+2*k]=2*(v[2+2*k]-v[1+2*k]);}
 let row=e.iter().map(|f|h.iter().zip(f).map(|(x,z)|x.pow(*z as u32)).product::<i64>()).collect::<Vec<_>>();grid.push(row);
 raw.push((v.to_vec(),if d==8 {R::new(t[9].into(),t[10].into())}else{R::zero()}));}
 let mut basis:Vec<Option<Vec<R>>>=vec![None;e.len()];let mut count=0;let mut rank=0;
 let rule=fs::read_to_string(&a[4]).unwrap();let mut w=std::collections::BTreeMap::<usize,R>::new();for l in rule.lines(){let v=l.split_whitespace().collect::<Vec<_>>(); w.insert(v[0].parse().unwrap(),R::new(v[1].parse().unwrap(),v[2].parse().unwrap()));}
 let mut tot=vec![R::zero();5];let mut pending:BTreeSet<usize>=w.keys().copied().collect();let mut files=BTreeSet::new();let mut seen=BTreeSet::new();
 for dir in &a[5..]{for z in fs::read_dir(dir).unwrap(){let p=z.unwrap().path();if p.file_name().unwrap().to_str().unwrap().starts_with("."){continue;} if p.extension().map_or(false,|x|x=="json"||x=="jsonl"){files.insert(p);}}}
 for path in &files{let v:serde_json::Value=serde_json::from_slice(&fs::read(path).unwrap()).unwrap();
  let (ic,coord,gn,de)=if d==6 {("node","coordinate","groups","denominator")}else{("id","v","nums","den")};
  let mut id=v[ic].as_u64().unwrap() as usize;let coords:Vec<i64>=v[coord].as_array().unwrap().iter().map(|x|x.as_i64().unwrap()).collect();
  if d==8 && path.file_name().unwrap()=="pilot4.jsonl"{assert_eq!(id,0);id=1233;}
  assert_eq!(raw[id].0,coords);assert!(seen.insert(id));let den=v[de].as_str().unwrap().parse::<Z>().unwrap();assert!(den>Z::zero());
  let g:Vec<R>=v[gn].as_array().unwrap().iter().map(|x|R::new(x.as_str().unwrap().parse::<Z>().unwrap(),den.clone())).collect();assert_eq!(g.len(),5);
  if let Some(wei)=w.get(&id){for k in 0..5 {tot[k]+=&g[k]*wei;}assert!(pending.remove(&id));}
  let n=e.len();let mut row=grid[id].iter().map(|x|R::from_integer((*x).into())).chain(g.clone()).collect::<Vec<_>>();let mut dep=true;
  for j in 0..n{if row[j].is_zero(){continue}let f=row[j].clone();if let Some(rr)=&basis[j]{for i in j..n+5{if !rr[i].is_zero(){row[i]-=&f*&rr[i];}}}else{
   for a in &mut row[j..]{*a/=&f;} basis[j]=Some(row.clone());rank+=1;dep=false;break;}}
  if dep{assert!(row[n..].iter().all(|x|x.is_zero()),"noncovariant node {id}: {}",serde_json::to_string(&row[n..].iter().map(|x|x.to_string()).collect::<Vec<_>>()).unwrap());}
  count+=1;
 }
 println!("physical d={d}, exact row relations all five components: snapshots {count}, independent {rank}, dependent {}, pending {} {:?}",count-rank,pending.len(),pending);
 if pending.is_empty(){let z:R=tot.iter().sum();let b=&z / Z::from(if d==6 {7}else{1}); println!("{}",serde_json::json!({"d":d,"groups":tot.iter().map(ToString::to_string).collect::<Vec<_>>(),"integral":z.to_string(),"coefficient":b.to_string()}));}
 let _=old;}
