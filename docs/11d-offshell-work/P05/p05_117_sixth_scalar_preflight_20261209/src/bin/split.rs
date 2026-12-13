use std::{fs,collections::BTreeMap};use num_bigint::BigInt as Z;use num_rational::BigRational as Q;use num_traits::Zero;use serde_json::{Value as V,json};use sha2::{Sha256,Digest};
fn q(a:i64,b:i64)->Q{Q::new(a.into(),b.into())}
fn z(v:&V)->Z{v.as_str().unwrap().parse().unwrap()}
fn integers(l:&str)->Vec<i64>{l.split_whitespace().map(|t|t.parse().unwrap()).collect()}
fn v(x:&V)->Vec<i64>{x.as_array().unwrap().iter().map(|x|x.as_i64().unwrap()).collect()}
fn pin(p:&str)->(String,String){let s=fs::read_to_string(p).unwrap();let h=format!("{:x}",Sha256::digest(s.as_bytes()));(s,h)}
// Independent exact closed binomial expansion for (1+z)^-2[(1+(1+z)^-1/2)/2]^8.
fn prefixes()->Vec<Vec<Q>>{let s=6;
let mut p=vec![q(0,1);s+1];
let choose=[1,8,28,56,70,56,28,8,1];
for (j,b) in choose.into_iter().enumerate(){let mut g=q(b,256);
for i in 0..=s{p[i]+=&g;g*=q(-(j as i64+4+2*i as i64),2*(i+1)as i64);}}
let mut out=vec![p];for l in 1..=12{let a=&out[l-1];out.push((0..=s).map(|i|(0..=i).map(|r|&a[i-r]*q(if r%2==0{1}else{-1},2*r as i64+1)).sum()).collect());}
assert_eq!(out[0][1],q(-4,1));assert_eq!(out[0][2],q(41,4));assert_eq!(out[0][3],q(-85,4));
assert!(out.iter().all(|a|a.iter().enumerate().all(|(n,b)|b*q(if n%2==0{1}else{-1},1)>q(0,1))));out}
fn extract(e:&V,pre:&[Vec<Q>])->Vec<Vec<Q>>{
 assert_eq!(e["order"],6);let den=z(&e["den"]);assert!(den>Z::from(0));
 let mut same=vec![vec![q(0,1);7];7];
 let a=e["splits"].as_array().unwrap();assert_eq!(a.len(),7);
 for(k,row)in a.iter().enumerate(){let r=row.as_array().unwrap();assert_eq!(r.len(),7);
 let mut byk=Z::from(0);
 for (n,angle) in r.iter().enumerate(){let t=angle.as_array().unwrap();assert_eq!(t.len(),13);
 for(l,num) in t.iter().enumerate(){let m=z(num);if m.is_zero(){continue;}assert!(k+n<=6&&l+2*n<=12);
 byk+=&m;
 let f=Q::new(m,den.clone());
 for b in 0..=n{same[6-b][k]+=&f*&pre[l][n-b]/&pre[l][n];}
 }}
 assert_eq!(byk,z(&e["nums"][k]));}
 same
}
fn main(){let a:Vec<_>=std::env::args().collect();let pre=prefixes();
 if a[1]=="pilot"{
 let (f,h)=pin(&a[2]);let (w,j)=pin(&a[3]);let x:V=serde_json::from_str(&f).unwrap();let old:V=serde_json::from_str(&w).unwrap();
 assert_eq!(x["v"],old["v"]);assert_eq!(x["q"],1);let r=extract(&x,&pre);let d=z(&old["den"]);
 for k in 0..=4{assert_eq!(r[4][k],Q::new(z(&old["nums"][k]),d.clone()));}
 assert_eq!(r[0][0],q(1,1));
 let print=|s:usize|r[s].iter().fold(q(0,1),|a,b|a+b).to_string();
 println!("{}",json!({"order_six_node_sha":h,"archived_order_four_node_sha":j,"quartic_group_matches":5,"axis_unaveraged_3":print(3),"axis_unaveraged_5":print(5),"axis_unaveraged_6":print(6),"prefix_nonzero":91}));return;}
 let (file,weights_sha)=pin(&a[2]);let w:BTreeMap<usize,Q>=file.lines().map(|l|{let x=l.split_whitespace().collect::<Vec<_>>();assert_eq!(x.len(),3);(x[0].parse().unwrap(),Q::new(x[1].parse().unwrap(),x[2].parse().unwrap()))}).collect();
 let (file,grid_sha)=pin(&a[3]);
 let grid:Vec<Vec<i64>>=file.lines().map(|l|integers(l)[..9].to_vec()).collect();let eq=[1,-2,2,-2,2,-2,2,-2,2];
 let mut receipts=BTreeMap::new();for f in fs::read_dir(&a[4]).unwrap(){
 let f=f.unwrap().path();let (s,h)=pin(f.to_str().unwrap());let e:V=serde_json::from_str(&s).unwrap();let x=v(&e["v"]);
 assert_eq!(e["q"].as_i64().unwrap(),eq.iter().zip(&x).map(|(q,v)|q*v*v).sum::<i64>());
 assert!(receipts.insert(x,(extract(&e,&pre),h)).is_none());}
 let mut tot=vec![vec![q(0,1);7];7];let mut seen=BTreeMap::new();let mut missing=vec![];
 for (i,w) in w{if let Some((u,h))=receipts.get(&grid[i]){assert!(seen.insert(i,h).is_none());for s in 0..=6{for k in 0..=6{tot[s][k]+=&w*&u[s][k]/q((-2i64).pow((6-s) as u32),1);}}}else{missing.push(i);}}
 if !missing.is_empty(){println!("{}",json!({"missing":missing,"signed_nodes":seen.len()}));return;}
 let sum:Vec<Q>=tot.iter().map(|r|r.iter().cloned().sum()).collect();
let arch=include_str!("../../archived-quartic-check8.log");
assert_eq!(format!("{:x}",Sha256::digest(arch.as_bytes())),"eda02c64b325ec7ebdeeaa75758ae5e1ea431e838a99a5ad3bfdf9f600e23e0e");
let arch4:V=serde_json::from_str(arch.lines().last().unwrap()).unwrap();
for k in 0..5{assert_eq!(tot[4][k].to_string(),arch4["groups"][k].as_str().unwrap());}
assert_eq!(sum[0],q(1,1));assert_eq!(sum[1],q(9,1));assert_eq!(sum[2],q(93,2));assert_eq!(sum[4],q(674,1));
 println!("{}",json!({"scope":"normalized selected one-edge physical scalar trace; not beta Gram","grid_sha":grid_sha,"weights_sha":weights_sha,"node_sha_by_id":seen,"unsigned":false,"quartic_group_controls":5,"quartic_archive_sha":"eda02c64b325ec7ebdeeaa75758ae5e1ea431e838a99a5ad3bfdf9f600e23e0e","a3":sum[3].to_string(),"a5":sum[5].to_string(),"a6":sum[6].to_string(),"nodes":seen.len(),"groups":tot.iter().map(|r|r.iter().map(ToString::to_string).collect::<Vec<_>>()).collect::<Vec<_>>(),"a":sum.iter().map(ToString::to_string).collect::<Vec<_>>()}));
}
