use num_bigint::BigInt;
use num_rational::BigRational;
use serde_json::{json,Value};
use sha2::{Digest,Sha256};
use std::{collections::BTreeMap as M,fs,process::Command};
const CHART:&str="0e22c5ec8c19aa39dfcb343c57ef2fc402de867a63d7c67af54ee7c66502646c";
const GAMMA:&str="330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b";
const SEED:&str="8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796";
const REDUCTION:&str="d80753088b94613460bcc2b5e04856146228a8165560a6b7e829e7dac1046f0e";
const P:[usize;4]=[0,7,24,31];
type Polynomial=M<(i8,i8),i128>;
type Coord=Vec<Polynomial>;
fn pin(p:&str,h:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),h);b}
fn p(x:i128)->Polynomial{if x==0 {M::new()} else{M::from([((0,0),x)])}}
fn add(z:&mut Polynomial,x:&Polynomial,c:i128){
 for (&k,&a)in x{*z.entry(k).or_insert(0)+=c*a;}z.retain(|_,q|*q!=0);
}
fn mul(x:&Polynomial,y:&Polynomial)->Polynomial{
 let mut v=Polynomial::new();for (&(i,j),&a)in x{for (&(k,l),&b)in y{
  *v.entry((i+k,j+l)).or_insert(0)+=a*b;
 }}v.retain(|_,x|*x!=0);v
}
fn mon(x:&Coord,w:&[usize])->Polynomial{w.iter().fold(p(1),|v,&i|mul(&v,&x[i]))}
fn evaluate(x:&Polynomial,u:i128,v:i128)->i128{x.iter().map(|(&(i,j),&q)|q*u.pow(i as u32)*v.pow(j as u32)).sum()}
fn evaluate_unit_or_poly(x:&Polynomial,z:i128)->i128{
 x.iter().map(|(&(i,j),&q)|{assert_eq!(j,0);q*if i>=0{z.pow(i as u32)}else{assert_eq!(z.abs(),1);z.pow(i.unsigned_abs()as u32)}}).sum()
}
fn direct(x:[i128;32],op:&Value,z:i128)->[i128;32]{
 let mut y=x;
 match op["kind"].as_str().unwrap(){
 "unipotent"=>for (i,j,c)in sp(op){for k in [0,16]{y[i+k]+=z*c*x[j+k];}},
 "torus"=>{assert_eq!(z.abs(),1);for (i,j,c)in sp(op){assert_eq!(i,j);for k in [0,16]{y[i+k]=z.pow(c.unsigned_abs() as u32)*x[i+k];}}},
 "radical-scale"=>for k in 0..16{y[k]=z*x[k];},
 "active-scale"=>for k in 16..32{y[k]=z*x[k];},
 _=>panic!()
 };y
}
fn point()->Coord{(0..32).map(|i|p(i128::from(P.contains(&i)))).collect()}
fn sp(op:&Value)->Vec<(usize,usize,i128)>{
 op["spin16"].as_array().unwrap().iter().map(|v|(v[0].as_u64().unwrap()as usize,v[1].as_u64().unwrap()as usize,v[2].as_i64().unwrap()as i128)).collect()
}
fn act(x:&Coord,op:&Value,b:i8)->Coord{
 let mon=|w|M::from([(if b==0{(w,0)}else{(0,w)},1)]);
 let mut y=x.clone();
 match op["kind"].as_str().unwrap(){
  "unipotent"=>{for (i,j,c) in sp(op){for k in [0,16]{add(&mut y[i+k],&mul(&x[j+k],&mon(1)),c);}}}
  "torus"=>{for (i,j,c) in sp(op){assert_eq!(i,j);for k in [0,16]{y[i+k]=mul(&x[i+k],&mon(c as i8));}}}
  "radical-scale"=>{for i in 0..16{y[i]=mul(&x[i],&mon(1));}}
  "active-scale"=>{for i in 16..32{y[i]=mul(&x[i],&mon(1));}}
  _=>panic!(),
 }
 y
}
fn sg(n:u32)->i128{1-2*i128::from(n%2)}
fn h(i:usize)->i128{sg((i&5).count_ones())}
fn quads(x:&Coord,g:&[u8])->Vec<Polynomial>{
 (0..11).map(|i|{
  let mut z=Polynomial::new();
  for a in 0..32{for b in 0..32{
    // Bilinear matrix CΓ_i with C reflected by the 32-label antidiagonal.
    let k=72+2*(1024*i+32*(31-a)+b);
    let v=2*i128::from(i16::from_le_bytes([g[k],g[k+1]]))*sg((a&21).count_ones());
    if v!=0{add(&mut z,&mul(&x[a],&x[b]),v);}
  }}z
 }).collect()
}
fn q(x:&Coord)->Polynomial{
 let mut v=mon(x,&[0,7,24,31]);add(&mut v,&mon(x,&[0,11,20,31]),2);
 add(&mut v,&mon(x,&[0,7,20,20]),-3);v
}
fn ig(i:usize,u:u8)->Option<(u8,i128)>{
 let j=i.min(15-i);let b=1u8<<j;
 if (u&b!=0)!=(i<8){return None}
 Some((u^b,sg((u&(b-1)).count_ones())*if i<8{-2*h(i)}else{1}))
}
fn right(u:u8,n:&[(usize,usize,i128)])->M<u8,i128>{
 let mut v=M::new();
 for &(i,j,x)in n{if let Some((b,y))=ig(15-j,u){if let Some((c,z))=ig(i,b){
    *v.entry(c).or_insert(0)-=h(j)*x*y*z;
 }}}
 v.retain(|_,x|*x!=0);v
}
fn w(mask:u16)->Vec<usize>{(0..16).filter(|&i|mask>>i&1==1).collect()}
fn lab(i:usize,k:usize)->i128{1-2*((i>>(3-k))&1)as i128}
fn wt(m:u16,u:u8,rw:&[[i128;4]])->[i128;4]{
 let rad=w(m);std::array::from_fn(|k|rw[u as usize][k]+rad.iter().map(|&i|lab(i,k)).sum::<i128>())
}
fn exterior(mask:u16,n:&[(usize,usize,i128)])->M<u16,i128>{
 let mut v=M::new();
 for (p,j)in w(mask).into_iter().enumerate(){for &(i,j0,x)in n{
  if j!=j0||(j!=i&&mask>>i&1==1){continue}
  let mut word=w(mask);word[p]=i;
  let parity=word.iter().enumerate().map(|(i,&j)|word[i+1..].iter().filter(|&&a|a<j).count()).sum::<usize>();
  *v.entry(word.into_iter().map(|i|1u16<<i).sum()).or_insert(0)+=sg(parity as u32)*x;
 }}v.retain(|_,x|*x!=0);v
}
fn rat(a:&Value,b:&Value)->BigRational{BigRational::new(a.to_string().parse::<BigInt>().unwrap(),b.to_string().parse::<BigInt>().unwrap())}
fn as_strings(x:&BigRational)->Value{json!([x.numer().to_string(),x.denom().to_string()])}
fn main(){
 let a:Vec<_>=std::env::args().collect();assert!((5..=6).contains(&a.len()));
 let chart:Value=serde_json::from_slice(&pin(&a[1],CHART)).unwrap();
 let gamma=pin(&a[2],GAMMA);assert_eq!(&gamma[..8],b"SQPGATE1");
 let ops=chart["columns"].as_array().unwrap();assert_eq!(ops.len(),23);
 for g in ops {assert!(quads(&act(&point(),g,0),&gamma).iter().all(Polynomial::is_empty));}
 let ordered=act(&act(&point(),&ops[0],0),&ops[1],1);
 let reverse=act(&act(&point(),&ops[1],1),&ops[0],0);
 assert!(quads(&ordered,&gamma).iter().all(Polynomial::is_empty));
 assert!(quads(&reverse,&gamma).iter().all(Polynomial::is_empty));
 let q0=q(&ordered);let q1=q(&reverse);
 assert_eq!(q0,Polynomial::from([((0,0),1),((1,1),3),((2,0),-3)]));
 assert_eq!(q1,Polynomial::from([((0,0),1),((1,1),3),((2,0),-3),((3,1),-3)]));
 let mut num=P.into_iter().fold([0;32],|mut v,i|{v[i]=1;v});
 // Direct integer point action, not substitution in the restricted polynomial.
 for (i,par) in [(0,2),(1,-1)]{let old=num;for (u,v,c)in sp(&ops[i]){for k in [0,16]{num[u+k]+=par*c*old[v+k];}}}
 let n=num[0]*num[7]*num[24]*num[31]+2*num[0]*num[11]*num[20]*num[31]-3*num[0]*num[7]*num[20]*num[20];
 assert_eq!(n,-17);assert_eq!(n,evaluate(&q0,2,-1));
 let quads_control=quads(&ordered,&gamma);assert_eq!(quads_control.len(),11);
 let mut all_nodes=[0;32];for i in P{all_nodes[i]=1;}
 let mut all_poly=point();
 let mut pars=vec![];for (i,g)in ops.iter().enumerate(){
  let v=if g["kind"]=="radical-scale" {2}else if i%2==0{-1}else{1};
  pars.push(v as i64);
  all_nodes=direct(all_nodes,g,v);
  let z=act(&all_poly,g,0);assert!(quads(&z,&gamma).iter().all(Polynomial::is_empty));
  all_poly=z.iter().map(|q|p(evaluate_unit_or_poly(q,v))).collect();
  assert_eq!(all_poly,all_nodes.iter().map(|&x|p(x)).collect::<Vec<_>>());
 }
 let all_value=all_nodes[0]*all_nodes[7]*all_nodes[24]*all_nodes[31]+2*all_nodes[0]*all_nodes[11]*all_nodes[20]*all_nodes[31]-3*all_nodes[0]*all_nodes[7]*all_nodes[20]*all_nodes[20];
 assert_eq!(q(&all_poly),p(all_value));
 // The entire first Cartan multigrading gives a check of the seed-side
 // sign and orientation using only slot labels, not value contractions.
 let diag:Vec<Vec<_>>=(0..4).map(|k|(0..16).map(|i|(i,i,lab(i,k))).collect()).collect();
 let wr:Vec<_>=(0..=255u8).map(|u|std::array::from_fn(|k|{let v=right(u,&diag[k]);assert!(v.keys().all(|&i|i==u));
     let w=v.get(&u).copied().unwrap_or(0);assert_eq!(w%4,0);w/4})).collect();
 let allowed:Vec<Vec<[i128;4]>>=(0..=4).map(|r|(0..=r).flat_map(|b|(0..=4-r).map(move|a|
     std::array::from_fn(|k|b*lab(0,k)+(r-b)*lab(7,k)+a*lab(8,k)+(4-r-a)*lab(15,k)))).collect()).collect();
 let plane=[20usize,24,31];
 let pack=|s:&[usize]|s.iter().fold(0,|v,&i|32*v+i);
 let mut pure_plane_keys=std::collections::BTreeSet::new();
 for u in 0..=4{for v in 0..=4-u{let w=4-u-v;
   let word:Vec<_>=std::iter::repeat_n(plane[0],u).chain(std::iter::repeat_n(plane[1],v)).chain(std::iter::repeat_n(plane[2],w)).collect();
   pure_plane_keys.insert(pack(&word));
 }}
 assert_eq!(pure_plane_keys.len(),15);
 let table=pin(&a[4],REDUCTION);let mut lines=std::str::from_utf8(&table).unwrap().lines();
 assert_eq!(lines.next().unwrap(),"pivot_packed\tprimitive_relation_packed_index:coefficient");
 let mut counted=0;
 for l in lines{let (p,rest)=l.split_once('\t').unwrap();let p=p.parse::<usize>().unwrap();
  assert!(!pure_plane_keys.contains(&p));
  for ent in rest.split_whitespace(){let (k,c)=ent.split_once(':').unwrap();let k=k.parse::<usize>().unwrap();
   assert_ne!(c.parse::<i64>().unwrap(),0);
   assert!(!pure_plane_keys.contains(&k),"reduction row touches a pure plane monomial");
  }
  counted+=1;
 }
 assert_eq!(counted,5742);
 for (j,&i)in plane.iter().enumerate(){
  for &k in &plane[j..]{
   let x:Coord=(0..32).map(|a|p(i128::from(a==i||a==k))).collect();
   assert!(quads(&x,&gamma).iter().all(Polynomial::is_empty));
  }
 }
 pin(&a[3],SEED);
 let gz=Command::new("gzip").args(["-dc",&a[3]]).output().unwrap();assert!(gz.status.success());
 let j:Value=serde_json::from_slice(&gz.stdout).unwrap();let en=j["entries"].as_array().unwrap();assert_eq!(en.len(),216712);
 let n=sp(&ops[0]);let targets=[(46399u16,191u8),(46879u16,47u8)];
 let mut jets=vec![BigRational::from_integer(0.into());2];let mut contributions=vec![vec![];2];let mut checks=0;
 let mut anchor=None;
 let mut plane_rows=M::new();
 for q in en{
  let m=q[3].as_array().unwrap().iter().map(|i|1u16<<i.as_u64().unwrap()).sum::<u16>();
  let r=q[1].as_i64().unwrap()as i128;let u=q[2].as_u64().unwrap()as u8;let o=q[0].as_i64().unwrap();
  let weight=wt(m,u,&wr);
  assert_eq!(weight[0],2*r-4,"wrong compact diagonal convention");
  assert!(allowed[r as usize].contains(&weight),"wrong full Cartan convention at {r},{u},{m}: {weight:?}");
  checks+=1;
  if r==0&&a.len()==6 {
   let monomials:Vec<_>=(0..=4).filter(|&e|(0..4).all(|k|e*lab(8,k)+(4-e)*lab(15,k)==weight[k])).collect();
   assert_eq!(monomials.len(),1);
   let e=monomials[0] as usize;
   let word:Vec<_>=std::iter::repeat_n(24,e).chain(std::iter::repeat_n(31,4-e)).collect();
   let k=pack(&word);assert!(pure_plane_keys.contains(&k));
   assert!(plane_rows.insert((o,u,m,k),rat(&q[4],&q[5])).is_none());
  }
  if r!=0||o!=0{continue}
  if (u,m)==(191,46879){
   assert_eq!(weight,[-4,2,2,2]);assert!(anchor.replace(rat(&q[4],&q[5])).is_none());
  }
  for (i,&tgt) in targets.iter().enumerate(){
   let right=if m==tgt.0{right(u,&n).get(&tgt.1).copied().unwrap_or(0)}else{0};
   let wedge=if u==tgt.1{4*exterior(m,&n).get(&tgt.0).copied().unwrap_or(0)}else{0};
   let c=right+wedge;
   if c==0{continue}
   let v=rat(&q[4],&q[5]);jets[i]+=&v*BigRational::new(c.into(),4.into());
   contributions[i].push(json!({"source":[o,r as i64,u,m],"right_action_four_times":right as i64,"exterior_action_four_times":wedge as i64,"source_rational":as_strings(&v)}));
  }
 }
 assert!(jets.iter().all(|x|*x.numer()!=BigInt::from(0)));
 assert!(contributions[0].iter().all(|x|x["right_action_four_times"]==0));
 assert!(contributions[1].iter().all(|x|x["exterior_action_four_times"]==0));
 let pivot=anchor.unwrap();
 let two_plane:Vec<_>=(0..=4).filter(|&j|(0..4).all(|k|j*lab(8,k)+(4-j)*lab(15,k)==[-4,2,2,2][k])).collect();
 assert_eq!(two_plane,[3]);
 let anchor_data=json!({"r_u_m":[0,191,46879],"compact_weight_doubled":[-4,2,2,2],"standard_monomial":[24,24,24,31],"packed_index":pack(&[24,24,24,31]),"exact":as_strings(&pivot)});
 let receipts:Vec<_>=targets.into_iter().zip(jets).zip(contributions).map(|(((m,u),v),rows)|{
  let weight=wt(m,u,&wr);
  let mut monomials=vec![];
  for a in 0..=4{for b in 0..=4-a{let c=4-a-b;
   let x=std::array::from_fn(|k|a*lab(4,k)+b*lab(8,k)+c*lab(15,k));
   if x==weight {monomials.push([a as i64,b as i64,c as i64]);}
  }}
  assert_eq!(monomials.len(),1);assert_eq!(monomials[0][0],1);
  json!({"chart_direction":0,"order":1,"target_delta_r_right_dual":[0,0,u as i64,m as i64],"sources":rows,"exact":as_strings(&v),"compact_weight_doubled":weight.map(|x|x as i64),"exact_restricted_quartic_coefficient":{"coordinate_plane":plane,"monomial_exponents":monomials[0],"standard_monomial":[20,24,24,31],"packed_index":pack(&[20,24,24,31]),"rational":as_strings(&v)}})
 }).collect();
 if a.len()==6 {
  assert_eq!(plane_rows.len(),18856);
  let mut s=String::from("delta_power\tright_active_mask\tdual_radical_mask\tcommon_quartic_key\tnumerator\tdenominator\n");
  for ((o,u,m,k),n)in plane_rows{s+=&format!("{o}\t{u}\t{m}\t{k}\t{}\t{}\n",n.numer(),n.denom());}
  fs::write(&a[5],s).unwrap();
 }
 println!("{}",json!({"schema":"p05-literal-quartic-restriction-and-seed-jet-v4","chart_sha":CHART,"gamma_sha":GAMMA,"seed_sha":SEED,"pure_spinor_quadric_restrictions":594,"quartic_coefficients_ordered_t_s":q0.into_iter().map(|((i,j),x)|[i as i64,j as i64,x as i64]).collect::<Vec<_>>(),"quartic_coefficients_reverse_s_t":q1.into_iter().map(|((i,j),x)|[i as i64,j as i64,x as i64]).collect::<Vec<_>>(),"literal_integer_control_t_s":[2,-1,-17],"all_23_parameters":pars,"all_23_point":all_nodes.map(|x|x as i64),"all_23_quartic_value":all_value as i64,"whole_seed_four_Cartan_bidegree_labels_checked":checks,"anchor_coefficient":anchor_data,"jets":receipts,"reduction_sha":REDUCTION,"reduction_rows_checked":counted,"plane_standard_monomial_keys":pure_plane_keys,"scope":"literal source restriction and transported directional derivatives from archived compact Morita seed; three common-basis quartic coefficients recovered, no physical read or global seed reconstruction","physical_reads":0}));
}
