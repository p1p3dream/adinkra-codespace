use num_bigint::BigInt;
use num_rational::BigRational as Q;
use serde_json::{json,Value};
use sha2::{Digest,Sha256};
use std::{collections::{BTreeMap as M,BTreeSet as S},fs,process::Command};
const SEED:&str="8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796";
const GAMMA:&str="330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b";
fn pin(p:&str,h:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),h);b}
fn qi(x:i64)->Q{Q::from_integer(x.into())}
fn q0()->Q{qi(0)}
fn ser(x:&Q)->[String;2]{[x.numer().to_string(),x.denom().to_string()]}
fn sg(n:u32)->i64{if n%2==0{1}else{-1}}
fn h(i:usize)->i64{sg((i&5).count_ones())}
type Op=Vec<(usize,usize,i64)>;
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
fn r_exp(v:&M<u8,Q>, tr:&Rt, param:&Q)->M<u8,Q>{
 let mut cur=v.clone();let mut tot=cur.clone();
 for j in 1..=17 {let mut next=M::new();for (&u,c) in &cur {for (u1,k) in &tr[u as usize] {add(&mut next,*u1,c*k*param/qi(j));}}
 if next.is_empty(){return tot} for (&u,c) in &next{add(&mut tot,u,c.clone());}cur=next;}panic!("non-nilpotent")
}
type Mat=[[i64;16];16];type Raw=[[i64;32];32];
fn id()->Mat{std::array::from_fn(|i|std::array::from_fn(|j|i64::from(i==j)))}
fn mul(a:Mat,b:Mat)->Mat{std::array::from_fn(|i|std::array::from_fn(|j|(0..16).map(|k|a[i][k]*b[k][j]).sum()))}
fn pow(x:Q,n:u32)->Q{x.pow(n as i32)}
// Exterior transpose row of g = mat/4. Apply the row rather than allocating exterior powers.
fn wedge(g:&Mat,m:u16)->M<u16,Q>{
 let mut v=M::from([(0u16,1i128)]); for i in 0..16{if m>>i&1==0{continue}
 let mut n=M::new();for (k,c) in v{for (j,&e) in g[i].iter().enumerate(){if e==0||k>>j&1!=0{continue}
 *n.entry(k|(1<<j)).or_insert(0)+=c*i128::from(e*sg((u32::from(k)>>(j+1)).count_ones()));}} n.retain(|_,e|*e!=0);v=n;}
 v.into_iter().map(|(k,c)|(k,Q::new(c.into(),BigInt::from(4u8).pow(m.count_ones())))).collect()
}
fn read_rows(seed:&Value)->M<(u8,u16),Vec<(i64,i64,Q)>>{let mut s=M::new(); for x in seed["entries"].as_array().unwrap(){
 let m=x[3].as_array().unwrap().iter().map(|v|1u16<<v.as_u64().unwrap()).sum::<u16>();
 let val=Q::new(x[4].to_string().parse::<BigInt>().unwrap(),x[5].to_string().parse::<BigInt>().unwrap());s.entry((x[2].as_u64().unwrap() as u8,m)).or_insert_with(Vec::new).push((x[0].as_i64().unwrap(),x[1].as_i64().unwrap(),val));}s}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert_eq!(a.len(),5);
 let gb=pin(&a[1],GAMMA);pin(&a[2],SEED);
 let z=Command::new("gzip").args(["-dc",&a[2]]).output().unwrap();assert!(z.status.success());
 let seed:Value=serde_json::from_slice(&z.stdout).unwrap(); let s=read_rows(&seed);
 let raw=|n:usize|->Raw{std::array::from_fn(|i|std::array::from_fn(|j|{let k=72+2*(1024*n+32*i+j);i16::from_le_bytes([gb[k],gb[k+1]]) as i64}))};
 let mut results=vec![];
 for (e,sp,hash) in [(1,&a[3],"c41718e6c32bc4f487e3c1dc7096d15c06090d0ba7718e466ca1f49225daf6bf"),(-1,&a[4],"f82299d8503bb8a97f28a564df5854617141a6c1cb3dfd045a8e8f4a16742ed2")]{
 let st:Value=serde_json::from_slice(&pin(sp,hash)).unwrap();
 let mut prod=id();let mut denom=1i64;let mut trs=vec![];
 for (i,j,num,den) in [(2,8,-3*e,2),(2,3,3*e,4),(3,7,e,1),(7,8,2*e,1)]{
 let (aa,bb)=(raw(i),raw(j));let mut n=[[0;16];16];let mut op=vec![];
 for u in 0..32{for v in 0..32{let c:i64=(0..32).map(|k|aa[u][k]*bb[k][v]).sum();if u<16&&v<16{n[u][v]=c;if c!=0{op.push((u,v,c))}}else if u>=16&&v>=16{assert_eq!(c,n[u-16][v-16]);}else{assert_eq!(c,0);}}}
 let mut t=id();for u in 0..16{for v in 0..16{t[u][v]=den*t[u][v]+num*n[u][v]}}prod=mul(t,prod);denom*=den;trs.push((right_transpose(&op),Q::new(num.into(),den.into())));}
 for row in &mut prod{for v in row{assert_eq!((*v*4)%denom,0);*v=*v*4/denom;}}
 let mut cache_u=M::new();let mut cache_m=M::new();let mut reads=vec![];let mut poly=M::new();let mut mutated=M::new();let mut total_hits=0;
 for x in st["rows"].as_array().unwrap().iter().cloned().chain(std::iter::once(json!([191,46879,0]))){
 let (u,m)=(x[0].as_u64().unwrap() as u8,x[1].as_u64().unwrap() as u16);let wt=Q::new(x[2].as_i64().unwrap().into(),st["denominator"].as_i64().unwrap().into());
 let vr=cache_u.entry(u).or_insert_with(||{let mut v=M::from([(u,qi(1))]);for (t,p) in trs.iter().rev(){v=r_exp(&v,t,p);}v});
 let ve=cache_m.entry(m).or_insert_with(||wedge(&prod,m));
 let mut d=M::new();let mut hits=0;
 for (&ur,cr) in vr.iter(){for (&mr,cm) in ve.iter(){if let Some(vals)=s.get(&(ur,mr)){let c=cr*cm; for (p,r,num) in vals{
 let weight=Q::new(BigInt::from(if (4-r)%2==0{1}else{-1}), BigInt::from(2).pow(*r as u32));add(&mut d,(*p,*r),&c*num*weight);}hits+=1;}}}
 if wt==q0(){ // calibrated homogeneous pilot output also at this off-ray point
 let old=&s[&(u,m)].iter().find(|(p,r,_)|*p==0&&*r==0).unwrap().2;
 let checked=d.get(&(0,0)).unwrap();assert_eq!(checked,&(old/qi(16)));reads.push(json!({"isolated_pivot_control":ser(checked),"equals_old_over":16,"marked_raw_multiplier":128}));continue;}
 for (&(p,r),x) in &d{add(&mut poly,p,x*&wt); if r!=0 {add(&mut mutated,p,x*&wt*qi(-1))}else{add(&mut mutated,p,x*&wt)}}
 reads.push(json!({"u":u,"m":m,"native_hits":hits,"terms":d.into_iter().map(|((p,r),v)|json!([p,r,ser(&v)])).collect::<Vec<_>>()})); total_hits+=hits;
 }
 let at=|p:&M<i64,Q>,v:Q|p.iter().fold(q0(),|z,(k,c)|z+c*pow(v.clone(),*k as u32));
 let fixed=Q::new(3.into(),2.into());let value=at(&poly,fixed.clone()); let wrong=at(&mutated,fixed.clone());
 assert_ne!(value,q0()); assert_ne!(value,wrong);
 results.push(json!({"edge_sign":e,"positive_reference_seed_only":true,"s":2,"delta_curve":"-3/2","polynomial_in_seed_normal":poly.iter().map(|(k,v)|json!([k,ser(v)])).collect::<Vec<_>>(),"at_seed_normal_plus_three_halves":ser(&value),"at_seed_normal_minus_three_halves":ser(&at(&poly,-fixed)),"mutation_negate_positive_radical_degrees":ser(&wrong),"native_join_hits":total_hits,"raw_target_native_order":st["target"],"terms":reads}));
 }
 println!("{}",json!({"scope":"signed raw coefficient in the common positive seed chart before opposite deck transport; b=0, vacuum constant 1; no compact-projected matrix entry","seed_sha":SEED,"gamma_sha":GAMMA,"results":results}));
}
