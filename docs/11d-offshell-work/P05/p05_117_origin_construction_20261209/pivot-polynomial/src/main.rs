use num_bigint::BigInt;
use num_rational::BigRational as Q;
use serde_json::{json,Value};
use sha2::{Digest,Sha256};
use std::{collections::{BTreeMap as M,BTreeSet as S,VecDeque},fs,process::Command};
const SEED:&str="8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796";
const GAMMA:&str="330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b";
const RED:&str="d80753088b94613460bcc2b5e04856146228a8165560a6b7e829e7dac1046f0e";
fn pin(p:&str,h:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),h);b}
fn qi(x:i64)->Q{Q::from_integer(x.into())}
fn q0()->Q{qi(0)}
fn ser(x:&Q)->[String;2]{[x.numer().to_string(),x.denom().to_string()]}
fn sg(n:u32)->i64{if n%2==0{1}else{-1}}
fn h(i:usize)->i64{sg((i&5).count_ones())}
fn lw(i:usize,r:usize)->i64{1-2*((i>>(3-r))&1)as i64}
type Op=Vec<(usize,usize,i64)>;
fn root(r:usize,up:bool)->Op{
 let d=|k|if k==r{2}else if r<3&&k==r+1{-2}else{0};
 (0..16).flat_map(|i|(0..16).map(move|j|(i,j)))
 .filter(|&(i,j)|(0..4).all(|k|lw(i,k)-lw(j,k)==d(k)))
 .map(|(i,j)|if up{(i,j,1)}else{(j,i,1)}).collect()
}
fn ig(i:usize,u:u8)->Option<(u8,i64)>{
 let j=i.min(15-i);let b=1u8<<j;
 if (u&b!=0)!=(i<8){return None}
 Some((u^b,sg((u&(b-1)).count_ones())*if i<8{-2*h(i)}else{1}))
}
fn right(u:u8,n:&Op)->M<u8,i64>{
 let mut v=M::new();
 for &(i,j,x)in n{if let Some((b,y))=ig(15-j,u){if let Some((c,z))=ig(i,b){*v.entry(c).or_insert(0)-=h(j)*x*y*z;}}}
 v.retain(|_,x|*x!=0);v
}
type Rt=Vec<Vec<(u8,Q)>>;
fn right_transpose(op:&Op)->Rt{
 let mut tr=vec![vec![];256];
 for i in 0..=255u8{for (j,q)in right(i,op){tr[j as usize].push((i,Q::new(q.into(),4.into())));}}
 tr
}
fn add<K:Ord+Copy>(z:&mut M<K,Q>,k:K,x:Q){let s=z.entry(k).or_insert_with(q0);*s+=x;if *s==q0(){z.remove(&k);}}
fn r_step(tr:&Rt,u:u8)->M<u8,Q>{
 let mut cur=M::from([(u,qi(1))]);let mut total=cur.clone();
 for j in 1..=16 {let mut n=M::new();
  for (&u,c)in &cur{for (k,v)in &tr[u as usize]{add(&mut n,*k,v*c/qi(j));}}
  if n.is_empty(){return total}
  for (&k,v)in &n{add(&mut total,k,v.clone());}cur=n;
 }panic!("non-nilpotent compact right generator")
}
fn trop(op:&Op,m:u16)->M<u16,i64>{
 // Exterior of I+N^T, with direct insertion and inversion counting.
 let mut v=M::from([(0,1)]);
 for i in (0usize..16).filter(|&i|m>>i&1==1){
  let mut v2=M::new();
  for (&k,&c)in &v{
   for (j,z)in std::iter::once((i,1)).chain(op.iter().filter(|(u,_,_)|*u==i).map(|(_,j,s)|(*j,*s))){
    let b=1u16<<j;
    if k&b!=0{continue}
    *v2.entry(k|b).or_insert(0)+=c*z*sg(((k as u32)>>(j+1)).count_ones());
   }
  }
  v2.retain(|_,x|*x!=0);v=v2;
 }v
}
fn dot_seed(word:&[usize],roots:&[Op],ri:&[Rt],seed:&M<(u8,u16),Q>)->(Q,usize,usize){
 let mut vr=M::from([(191,qi(1))]);let mut ve=M::from([(46879,qi(1))]);
 for &k in word.iter().rev(){
  let mut w=M::new();for (&u,c)in &vr{for (v,d)in r_step(&ri[k],u){add(&mut w,v,c*d);}}vr=w;
  let mut w=M::new();for (&m,c)in &ve{for (v,d)in trop(&roots[k],m){add(&mut w,v,c*qi(d));}}ve=w;
 }
 let mut z=q0();let mut n=0;
 for (&u,a)in &vr{for (&m,b)in &ve{if let Some(s)=seed.get(&(u,m)){z+=a*b*s;n+=1;}}}
 (z,vr.len()*ve.len(),n)
}
fn step(x:[i64;8],op:&Op)->[i64;8]{
 let mut y=x;
 for &(i,j,v)in op{assert_eq!(i/8,j/8);if i>=8{y[i-8]+=v*x[j-8];}}
 y
}
fn mon(x:[i64;8],a:&[usize;4])->i64{a.iter().map(|&k|x[k]).product()}
fn invariant(x:[i64;8])->i64{x[0]*x[7]-x[1]*x[6]+x[2]*x[5]-x[3]*x[4]}
fn insert(v:[i64;5],p:&mut Vec<(usize,[Q;5])>)->bool{
 let mut w=v.map(qi);
 for (i,r)in p.iter(){let z=w[*i].clone();for k in 0..5{w[k]-=&z*&r[k];}}
 if let Some(i)=w.iter().position(|x|*x!=q0()){let z=w[i].clone();for v in &mut w{*v/=&z;}p.push((i,w));true}else{false}
}
fn solve(mut v:Vec<Vec<Q>>)->(Vec<Q>,Q){
 let mut det=qi(1);
 for i in 0..5{
  let j=(i..5).find(|&j|v[j][i]!=q0()).unwrap();
  if i!=j{v.swap(i,j);det=-det;}
  let diag=v[i][i].clone();det*=&diag;for a in &mut v[i]{*a/=&diag;}
  let x=v[i].clone();
  for (j,r)in v.iter_mut().enumerate(){if i==j{continue}let z=r[i].clone();for k in 0..6{r[k]-=&z*&x[k];}}
 }(v.into_iter().map(|x|x[5].clone()).collect(),det)
}
fn pure_plane(g:&[u8]){
 // Every polarized gamma form on the eight active labels is zero.
 for i in 0..11{for a in 24usize..32{for b in a..32{
  let u=72+2*(1024*i+32*(31-a)+b);let v=72+2*(1024*i+32*(31-b)+a);
  let x=i64::from(i16::from_le_bytes([g[u],g[u+1]]))*sg((a&21).count_ones());
  let y=i64::from(i16::from_le_bytes([g[v],g[v+1]]))*sg((b&21).count_ones());
  assert_eq!(x+y,0);
 }}}}
fn keys()->Vec<[usize;4]>{
 let mut out=vec![];
 for a in 0..8{for b in a..8{for c in b..8{for d in c..8{
  let w=[a,b,c,d];if (0..3).all(|j|w.iter().filter(|&i|i>>j&1==1).count()==1){out.push(w);}
 }}}}out
}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert_eq!(a.len(),4);
 let g=pin(&a[1],GAMMA);assert_eq!(&g[..8],b"SQPGATE1");pure_plane(&g);
 let tab=pin(&a[2],RED);
 let monomials=keys();assert_eq!(monomials.len(),5);
 let pack=|w:&[usize;4]|w.iter().fold(0,|v,i|32*v+i+24);
 let mut keys=S::new();for w in &monomials{assert!(keys.insert(pack(w)));}
 let mut rows=0;
 for l in std::str::from_utf8(&tab).unwrap().lines().skip(1){let(p,vs)=l.split_once('\t').unwrap();assert!(!keys.contains(&p.parse().unwrap()));for x in vs.split_whitespace(){let(i,_)=x.split_once(':').unwrap();assert!(!keys.contains(&i.parse().unwrap()));}rows+=1;}
 assert_eq!(rows,5742);
 pin(&a[3],SEED);let z=Command::new("gzip").args(["-dc",&a[3]]).output().unwrap();assert!(z.status.success());
 let d:Value=serde_json::from_slice(&z.stdout).unwrap();let es=d["entries"].as_array().unwrap();assert_eq!(es.len(),216712);
 let mut seed=M::new();for q in es{
  if q[0]!=0||q[1]!=0{continue}
  let u=q[2].as_u64().unwrap()as u8;let m=q[3].as_array().unwrap().iter().map(|i|1u16<<i.as_u64().unwrap()).sum();
  let x=Q::new(q[4].to_string().parse::<BigInt>().unwrap(),q[5].to_string().parse::<BigInt>().unwrap());
  assert!(seed.insert((u,m),x).is_none());
 }
 assert_eq!(seed.len(),2706);
 let ops:Vec<_>=(1..=3).flat_map(|r|[true,false].map(move |u|root(r,u))).collect();
 // On the full eight-coordinate plane each root also preserves the
 // signed Spin(7) norm, verified by quadratic polarization.
 for op in &ops{for i in 0..8{for j in i..8{
  let mut x=[0;8];x[i]=1;x[j]=1;
  assert_eq!(invariant(step(x,op)),invariant(x));
 }}}
 let tr:Vec<_>=ops.iter().map(right_transpose).collect();
 let x0=[1,0,0,0,0,0,0,1];let mut tested=0;
 let mut queue=VecDeque::from([(x0,vec![])]);let mut seen=S::from([x0]);
 let mut piv=vec![];let mut points=vec![];let mut hold=vec![];
 while let Some((x,w))=queue.pop_front(){
  let v:[i64;5]=std::array::from_fn(|i|mon(x,&monomials[i]));
  if insert(v,&mut piv){points.push((x,w.clone(),v));}
  else if piv.len()==5&&v.iter().filter(|&&q|q!=0).count()>=3{hold.push((x,w.clone(),v));if hold.len()==3{break}}
  tested+=1;assert!(tested<100000);
  if w.len()<6{for (i,o)in ops.iter().enumerate(){let y=step(x,o);if seen.insert(y){let mut s=w.clone();s.push(i);queue.push_back((y,s));}}}
 }
 assert_eq!(points.len(),5);assert_eq!(hold.len(),3);
 let mut aug=vec![];let mut data=vec![];
 for (x,w,v)in points{let (y,terms,hits)=dot_seed(&w,&ops,&tr,&seed);let mut a:Vec<_>=v.into_iter().map(qi).collect();a.push(y.clone());aug.push(a);
 data.push(json!({"point_24_through_31":x,"chronological_word":w,"monomials":v,"weight_support":terms,"archive_hits":hits,"exact":ser(&y)}));}
 let (x,det)=solve(aug);assert!(*det.numer()!=BigInt::from(0));
 assert_eq!(x,vec![x[0].clone(),-&x[0],x[0].clone(),-&x[0],q0()]);
 let mut hd=vec![];
 for (x0,w,v)in hold{let (y,terms,hits)=dot_seed(&w,&ops,&tr,&seed);let q:Q=v.into_iter().zip(&x).map(|(a,b)|qi(a)*b).sum();assert_eq!(q,y);
 hd.push(json!({"point_24_through_31":x0,"chronological_word":w,"monomials":v,"weight_support":terms,"archive_hits":hits,"exact":ser(&y)}));}
 let output:Vec<_>=monomials.into_iter().zip(x).map(|(a,c)|json!({"labels":a.map(|i|i+24),"packed":pack(&a),"coefficient":ser(&c)})).collect();
 println!("{}",json!({"schema":"p05-origin-full-pivot-polynomial-v1","seed_sha":SEED,"gamma_sha":GAMMA,"reduction_sha":RED,"quadric_polarizations":396,"reduction_rows_checked":rows,"coordinate":[0,0,191,46879],"compact_weight_doubled":[-4,2,2,2],"roots":"0..5 = roots B4 indices 1,2,3 each [raise,lower], polynomial I+N; chronological","candidates_tested":tested,"interpolation_exact_det":ser(&det),"points":data,"held_out":hd,"polynomial":output,"scope":"complete one coordinate reconstructed by covariance of archived compact scalar; no new physical evaluation","physical_reads":0}));
}
