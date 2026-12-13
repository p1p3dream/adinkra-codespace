use num_bigint::BigInt as Z;
use serde_json::json;
use sha2::{Digest,Sha256};
use std::collections::{BTreeMap as M,BTreeSet as S};
type K=(u8,u8,u16);
type V=M<K,Z>;
const P:i64=65521;
fn hash(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn gcd(mut a:i128,mut b:i128)->i128{while b!=0{(a,b)=(b,a%b);}a.abs()}
fn remove0(v:&mut V){v.retain(|_,x|*x!=Z::from(0));}
fn q(v:&V)->V{
 let mut o=V::new();for (&(r,u,m),x) in v{
  for j in [8u8,15]{if u>>(15-j)&1==0{*o.entry((r,u^(1<<(15-j)),m)).or_default()+=if (u&((1<<(15-j))-1)).count_ones()%2==0{x.clone()}else{-x};}}
  for j in [0u8,7]{if m>>j&1==0{*o.entry((r+1,u,m^(1<<j))).or_default()+=if ((m&((1<<j)-1)).count_ones()+u.count_ones())%2==0{x.clone()}else{-x};}}
 }remove0(&mut o);o
}
fn read(b:&[u8],cols:usize,g:usize)->Vec<(V,i128)> {
 let mut vs=vec![M::new();cols];let mut den=vec![1i128;cols];
 for l in std::str::from_utf8(b).unwrap().lines(){
  let a:Vec<i128>=l.split_whitespace().map(|s|s.parse().unwrap()).collect();
  let [i,r,u,m,n,d]=if a.len()==5{[0,a[0],a[1],a[2],a[3],a[4]]}else{a.try_into().unwrap()};let i=i as usize;
  assert!((0..=g as i128).contains(&r)&&d>0&&n!=0);
  let k=(r as u8,u8::try_from(u).unwrap(),u16::try_from(m).unwrap());
  assert_eq!(r+16-k.2.count_ones()as i128,5);assert_eq!((k.1.count_ones()+k.2.count_ones())%2,g as u32%2);
  assert!(vs[i].insert(k,(n,d)).is_none());den[i]=(den[i]/gcd(den[i],d)).checked_mul(d).unwrap();
 }
 vs.into_iter().zip(den).map(|(v,l)|(v.into_iter().map(|(k,(n,d))|(k,Z::from(n)*Z::from(l/d))).collect(),l)).collect()
}
fn fm(x:i64)->i64{x.rem_euclid(P)}
fn residue(x:&Z)->i64{fm((x%P).to_string().parse().unwrap())}
fn inv(mut x:i64)->i64{assert_ne!(x,0);let(mut o,mut e)=(1,P-2);while e>0{if e&1==1{o=fm(o*x)}x=fm(x*x);e>>=1;}o}
fn subspace(rows:&[Vec<i64>])->(Vec<usize>,Vec<usize>){
 let mut p=Vec::<(usize,Vec<i64>)>::new();let mut ri=vec![];
 for(i,row)in rows.iter().enumerate(){let mut v=row.clone();for(j,r)in &p{let x=v[*j];if x!=0{for (a,b) in v.iter_mut().zip(r){*a=fm(*a-x*b)}}}
  if let Some(j)=v.iter().position(|&x|x!=0){let a=inv(v[j]);v.iter_mut().for_each(|x|*x=fm(*x*a));p.push((j,v));ri.push(i);}
 }
 (ri,p.into_iter().map(|q|q.0).collect())
}
fn det(mut a:Vec<Vec<Z>>)->Z{
 let n=a.len();let mut s=1;let mut prev=Z::from(1);let zero=Z::from(0);
 for j in 0..n-1{
  let Some(i)=(j..n).find(|&i|a[i][j]!=zero)else{return zero};
  if i!=j{a.swap(i,j);s=-s}
  let p=a[j][j].clone();for i in j+1..n{for k in j+1..n{let v=&p*&a[i][k]-&a[i][j]*&a[j][k];assert_eq!(&v%&prev,zero);a[i][k]=v/&prev;}a[i][j]=Z::from(0);}
  prev=p;
 } a[n-1][n-1].clone()*s
}
fn defined(sets:&[V])->Vec<K>{sets.iter().flat_map(|v|v.keys().copied()).collect::<S<_>>().into_iter().collect()}
fn matrix(keys:&[K],v:&[V])->Vec<Vec<i64>>{keys.iter().map(|k|v.iter().map(|c|c.get(k).map_or(0,residue)).collect()).collect()}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert!((3..=4).contains(&a.len()));
 let s=std::fs::read(&a[1]).unwrap();let t=std::fs::read(&a[2]).unwrap();
 let x=read(&s,73,3);let y=read(&t,102,4);
 let dx:Vec<_>=x.iter().map(|(v,_)|q(v)).collect();
 assert!(dx.iter().all(|v|q(v).is_empty()));
 let mut joined:Vec<_>=y.into_iter().map(|(v,_)|v).collect();let kp=defined(&joined);assert_eq!(subspace(&matrix(&kp,&joined)).0.len(),102);
 let dy:Vec<_>=joined.iter().map(q).collect();
 let dykeys=defined(&dy);
 let (dypivot,dypivot_cols)=subspace(&matrix(&dykeys,&dy));
 assert_eq!(dypivot.len(),53);
 let outgoing_minor=det(dypivot.iter().map(|&i|dypivot_cols.iter().map(|&j|dy[j].get(&dykeys[i]).cloned().unwrap_or_default()).collect()).collect());
 assert_ne!(residue(&outgoing_minor),0);
 joined.extend(dx.clone());let kp=defined(&joined);assert_eq!(subspace(&matrix(&kp,&joined)).0.len(),102);
 let k=defined(&dx);let base=subspace(&matrix(&k,&dx));
 assert_eq!(base.0.len(),48);
 let matrix_digest=hash(dx.iter().enumerate().flat_map(|(i,v)|v.iter().map(move |((r,u,m),x)|format!("{i}\t{r}\t{u}\t{m}\t{x}\n"))).collect::<String>().as_bytes());
 if a.len()==3{println!("{}",json!({"ghost3_sha":hash(&s),"ghost4_sha":hash(&t),"integer_scaled_boundary_sha":matrix_digest,"arity":73,"output_arity":102,"union_support":k.len(),"rank":48,"exact_square_zero_columns":73,"scope":"source-only gravitational compact count-five differential, not detector calibration"}));return}
 let z=std::fs::read(&a[3]).unwrap();let (zv,zd)=read(&z,1,4).pop().unwrap();assert!(!zv.is_empty());assert!(q(&zv).is_empty());
 joined.push(zv.clone());let k=defined(&joined);assert_eq!(subspace(&matrix(&k,&joined)).0.len(),102);
 let mut ext=dx.clone();ext.push(zv.clone());let k=defined(&ext);
 let base=subspace(&matrix(&k,&dx));assert_eq!(base.0.len(),48);
 let cols:Vec<_>=base.1.into_iter().chain([73]).collect();
 let chosen:Vec<_>=ext.iter().enumerate().filter_map(|(i,v)|cols.contains(&i).then_some(v.clone())).collect();
 let mut cs=cols.clone();cs.sort_unstable();
 let (rr,_)=subspace(&matrix(&k,&chosen));assert_eq!(rr.len(),49);
 let keys:Vec<_>=rr.into_iter().map(|i|k[i]).collect();
 let at=|k:&K,c:usize|ext[c].get(k).cloned().unwrap_or_default();
 let a:Vec<Vec<Z>>=keys.iter().map(|k|cs.iter().map(|&c|at(k,c)).collect()).collect();
 let d=det(a.clone());assert_ne!(residue(&d),0);
 let cof:Vec<_>=(0..49).map(|j|{
  det(a.iter().enumerate().filter(|&(i,_)|i!=j).map(|(_,r)|r[..48].to_vec()).collect())*if j%2==0{1}else{-1}
 }).collect();
 let pairing=|v:&V|->Z{keys.iter().zip(&cof).filter_map(|(k,x)|v.get(k).map(|y|x*y)).sum()};
 assert!(dx.iter().all(|v|pairing(v)==Z::from(0)));assert_eq!(pairing(&zv),d);
 let linear:Vec<_>=keys.iter().zip(cof).filter(|(_,x)|*x!=Z::from(0)).map(|(&(r,u,m),x)|{let e=x*Z::from(zd);let val=fm(residue(&e)*inv(residue(&d)));json!([r,u,m,e.to_string(),d.to_string(),val])}).collect();
 println!("{}",json!({"schema":"p05-grav-count5-morita-detector-v1","ghost3_sha":hash(&s),"ghost4_sha":hash(&t),"normalized_class_sha":hash(&z),"integer_scaled_boundary_sha":matrix_digest,"arity":73,"output_arity":102,"actual_boundary_rank":48,"augmented_rank":49,"unit_augmented_minor_mod":residue(&d),"integer_augmented_minor":d.to_string(),"exact_boundary_dots_checked":73,"normalized_class_dot":1,"outgoing_rank":53,"outgoing_integer_minor":outgoing_minor.to_string(),"outgoing_minor_mod":residue(&outgoing_minor),"outgoing_pivot_keys":dypivot.iter().map(|&i|dykeys[i]).collect::<Vec<_>>(),"outgoing_pivot_cols":dypivot_cols,"cohomology_h4_dimension":1,"literal_read":linear,"scope":"literal evaluated homogeneous compact Morita singlet detector at the gravitational orbit; marked-to-singlet transport is separate"}));
}
