use std::{collections::BTreeMap as B,array::from_fn,fs};
use num_bigint::BigInt;use num_rational::BigRational as Q;use num_traits::Zero;use sha2::{Digest,Sha256};use serde_json::json;
const D:usize=7;type F=B<Vec<u8>,i64>;type S=[F;D];
fn zero()->S{from_fn(|_|F::new())}
fn unit()->S{let mut n=zero();n[0].insert(vec![],1);n}
fn scale(mut n:S,s:i64)->S{for x in &mut n{for v in x.values_mut(){*v*=s}}n}
fn add(mut a:S,b:&S)->S{for (u,v)in a.iter_mut().zip(b){for(k,x)in v{*u.entry(k.clone()).or_default()+=x;}u.retain(|_,c|*c!=0);}a}
fn mul(a:&S,b:&S)->S{let mut z=zero();for i in 0..D{for j in 0..D-i{for(x,c)in &a[i]{for(y,d)in &b[j]{let mut k=x.clone();k.extend_from_slice(y);*z[i+j].entry(k).or_default()+=c*d;}}}}for f in &mut z{f.retain(|_,c|*c!=0)}z}
fn inv(a:&S)->S{let u=add(unit(),&scale(a.clone(),-1));let mut p=unit();let mut z=p.clone();for _ in 1..D{p=mul(&p,&u);z=add(z,&p);}assert_eq!(mul(a,&z),unit());assert_eq!(mul(&z,a),unit());z}
fn d(a:&S,qdst:&S,qsrc:&S)->S{add(mul(qdst,a),&scale(mul(a,qsrc),-1))}
fn rev(a:&S)->S{from_fn(|i|a[i].iter().map(|(k,v)|(k.iter().copied().rev().collect(),*v)).collect())}
type Mat=B<(usize,usize),Q>;
fn pin(p:&str,h:&str)->String{let u=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&u)),h);String::from_utf8(u).unwrap()}
fn main(){
 let mut m=unit();for i in 1..D{m[i].insert(vec![i as u8],1);}
 let mut n=m.clone();for i in 3..D{n[i].clear();n[i].insert(vec![10+i as u8],1);}
 let im=inv(&m);let inn=inv(&n);
 let e=add(m.clone(),&scale(n.clone(),-1));let er=add(im.clone(),&scale(inn.clone(),-1));
 assert_eq!(er,scale(mul(&mul(&im,&e),&inn),-1));assert_eq!(er,scale(mul(&mul(&inn,&e),&im),-1));
 let mut qs=zero();let mut qd=zero();for i in 0..D{qs[i].insert(vec![30+i as u8],1);qd[i].insert(vec![if i==0{30}else{40+i as u8}],1);}
 let mut words=0;for(a,b,ex,ey)in [(&im,&n,&e,&er),(&inn,&m,&e,&er),(&m,&inn,&er,&e),(&n,&im,&er,&e)]{
   let path=add(mul(a,ex),&mul(ey,b));assert_eq!(path,zero());assert_eq!(rev(&path),zero());
   let (q0,q1)=if std::ptr::eq(ex,&e){(&qs,&qd)}else{(&qd,&qs)};
   let mut dw=add(mul(&d(a,q0,q1),ex),&mul(a,&d(ex,q1,q0)));
   dw=add(dw,&mul(&d(ey,q0,q1),b));dw=add(dw,&mul(ey,&d(b,q1,q0)));assert_eq!(dw,zero());
   let dagger_path=add(mul(&rev(ex),&rev(a)),&mul(&rev(b),&rev(ey)));assert_eq!(dagger_path,zero());
   words+=mul(a,ex).iter().map(|f|f.len()).sum::<usize>();
 }
 let incorrect=scale(mul(&mul(&im,&e),&im),-1);
 let rem=add(mul(&im,&e),&mul(&incorrect,&n));assert!(rem[..6].iter().all(F::is_empty));
 assert_eq!(rem[6],mul(&e,&e)[6]);assert_eq!(rem[6].len(),4);
 let dir=std::env::args().nth(1).unwrap();
 let parse=|name:&str,h:&str|{let mut ms=B::<String,Mat>::new();for row in pin(&format!("{dir}/{name}.tsv"),h).lines().skip(1){let t:Vec<_>=row.split('\t').collect();assert!(ms.entry(t[0].into()).or_default().insert((t[1].parse().unwrap(),t[2].parse().unwrap()),Q::new(t[3].parse().unwrap(),t[4].parse().unwrap())).is_none());}ms};
 let mm=parse("universal-even","29dce5c2af0d4c2087e1c3af8f29179df3cfeaf26e3952a9f31062815afb6b2d");let dual=parse("universal-even-dual","cc4a449774a663c8c1e51df563ae7b54add84d76bcdcc97ccac0d4024d2babad");
 let rat=|n:i64,t:i64|Q::new(BigInt::from(n),BigInt::from(t));
 let k=&mm["K"];let mut sq=Mat::new();for(&(i,b),x)in k{for (&(_,j),v)in k.range((b,0)..=(b,255)){*sq.entry((i,j)).or_default()+=x*v*rat(4,49);}}
 let names=["I","K","Omega","J","U"];let expected=[rat(4,7),rat(-24,49),rat(20,539),rat(-10,637),rat(4,49)];
 for (name,z)in names.iter().zip(&expected){let r:Q=dual[*name].iter().filter_map(|(k,x)|sq.get(k).map(|y|x*y)).sum();assert_eq!(&r,z);}
 for i in 0..256{for j in 0..256{let k=(i,j);let spec:Q=names.iter().zip(&expected).filter_map(|(n,c)|mm[*n].get(&k).map(|v|v*c)).sum();assert_eq!(sq.get(&k).cloned().unwrap_or_else(Q::zero),spec);}}
 println!("{}",json!({"scope":"signed reconstructed edge and its inverse only, through t^6 even and t^5 regular upper homotopy","correct_backtracking_orientations":4,"free_signed_words_cancelled_each_side_total":words,"coefficient_independent":true,"mutant":"replace N inverse on right of Hrev with M inverse","first_mutant_even_order":6,"first_mutant_primitive_order":5,"mutant_operator":"E3 squared","grade8_mutant_coordinates":expected[2..].iter().map(ToString::to_string).collect::<Vec<_>>(),"physical_cells":65536,"not":"not a numerical measurement of unbound M6 channels, historical chart cocycles or a global action"}));
}
