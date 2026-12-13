use serde_json::{json,Value};
use sha2::{Digest,Sha256};
use std::collections::BTreeMap as M;
type V=M<u8,i128>;
fn hash(b:&[u8])->String{format!("{:x}",Sha256::digest(b))}
fn read(p:&str,s:&str)->Value{let a=std::fs::read(p).unwrap();assert_eq!(hash(&a),s);serde_json::from_slice(&a).unwrap()}
fn sgn(n:u32)->i128{if n&1==0{1}else{-1}}
fn charge(i:usize,u:u8)->(u8,i128) {
 let j=i.min(15-i);let b=1<<j;
 let x=if i<8{if u&b!=0{2*sgn((i&5).count_ones())}else{0}}else if u&b==0{1}else{0};
 (u^b,x*sgn((u&(b-1)).count_ones()))
}
fn label(i:usize,k:usize)->i64{1-2*((i>>(3-k))&1)as i64}
fn spin(op:&[(usize,usize,i64)],u:u8)->V {
 let mut v=V::new();
 for &(j,i,z) in op {
  // Antisymmetrized form, exactly 4 times standard dSpin.
  let (a,x)=charge(15-i,u);let (b,y)=charge(j,a);
  let (c,q)=charge(j,u);let (d,h)=charge(15-i,c);
  assert_eq!(b,d);
  let z=z as i128*sgn((i&5).count_ones())*(x*y-q*h);
  assert_eq!(z%2,0);*v.entry(b).or_insert(0)+=z/2;
 }
 v.retain(|_,x|*x!=0);v
}
fn root(k:usize,up:bool)->Vec<(usize,usize,i64)>{
 let delta=|r|if r==k{2}else if k<3&&r==k+1{-2}else{0};
 (0..16).flat_map(|i|(0..16).map(move|j|(j,i))).filter(|&(j,i)|(0..4).all(|r|label(j,r)-label(i,r)==delta(r))).map(|(j,i)|if up{(j,i,1)}else{(i,j,1)}).collect()
}
fn apply(rs:&[V],v:&V)->V{let mut o=V::new();for (&u,x)in v{for (&w,y)in&rs[u as usize]{*o.entry(w).or_insert(0)+=x*y;}}o.retain(|_,x|*x!=0);o}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let b=read(&a[1],"0f6d44b813af3732d85f8192c930a841551656a45b91cd51d738ba1c023425f9");
 let t=read(&a[2],"7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1");
 let p=65521;
 let roots:Vec<Vec<V>>=(0..4).map(|r|(0..=255).map(|u|spin(&root(r,false),u)).collect()).collect();
 let mut allv=vec![];let mut allw=vec![];let mut deep=0;let mut weights=vec![];
 for u in 0..=255u8{
  let wt:[i64;4]=std::array::from_fn(|r|{
   let v=spin(&(0..16).map(|i|(i,i,label(i,r))).collect::<Vec<_>>(),u);
   let x=v.get(&u).copied().unwrap_or(0);
   assert_eq!(x%4,0);assert!(v.keys().all(|&w|w==u));
   let wt=(x/4)as i64;
   assert_eq!(wt.rem_euclid(p),(2*t["gate"][0][r][u as usize].as_i64().unwrap()).rem_euclid(p));wt
  });weights.push(wt);
 }
 for (u,target) in [(0,[4,0,0,0]),(192,[2,2,2,0])]{
  assert_eq!(weights[u],target);
  assert_eq!(weights.iter().filter(|w|**w==target).count(),1);
  assert!((0..4).all(|r|spin(&root(r,true),u as u8).is_empty()));
 }
 let mut num=[0;2];
 for row in b["rows"].as_array().unwrap(){
  let d=row["dimension"].as_u64().unwrap();
  let k=if d==44{num[0]+=1;0}else{assert_eq!(d,84);num[1]+=1;192};
  let word=row["chronological_lowering"].as_array().unwrap();
  deep=deep.max(word.len());let mut v=V::from([(k,1)]);
  for i in word{v=apply(&roots[i.as_u64().unwrap()as usize],&v);}
  let parse=|tag:&str|->M<u8,(i128,i128)>{
   row[tag].as_array().unwrap().iter().map(|q|{let j=q[0].as_u64().unwrap()as u8;
    assert_eq!(j.count_ones()%2,0);let n=q[1][0].as_str().unwrap().parse().unwrap();let s=q[1][1].as_str().unwrap().parse().unwrap();assert!(s>0&&s%65521!=0&&s%65537!=0);(j,(n,s))}).collect()
  };
  let original=parse("left_vector");assert_eq!(original.into_iter().map(|(j,(n,s))|{assert_eq!(s,1);(j,n)}).collect::<V>(),v);
  allv.push(v);allw.push(parse("left_dual"));
 }
 assert_eq!(num,[44,84]);assert_eq!(deep,18);
 let mut checked=0;
 for(i,r)in allw.iter().enumerate(){let d=r.values().map(|x|x.1).max().unwrap();assert!(r.values().all(|x|d%x.1==0));
  for(j,v)in allv.iter().enumerate(){let pairing=r.iter().map(|(k,(a,b))|v.get(k).copied().unwrap_or(0)*a*(d/b)).sum::<i128>();assert_eq!(pairing,if i==j{d}else{0});checked+=1;}
 }
 let even=(0..=255u8).filter(|u|u.count_ones()%2==0).count();
 assert_eq!(even,allv.len());
 for u in 0..=255u8{
  let(v,a)=charge(6,u);let(w,b)=charge(7,v);
  assert_eq!(if w==0{a*b}else{0},if u==192{-4}else{0});
 }
 println!("{}",json!({"schema":"p05-raw-count5-independent-Schur-bridge-audit-v1","bridge_sha":"0f6d44b813af3732d85f8192c930a841551656a45b91cd51d738ba1c023425f9","literal_pbw_words":128,"exact_dual_checks":checked,"whole_left_mask_count":256,"compact_complement":"opposite parity 128, every dual zero there","input_highest_weights":[[4,0,0,0],[2,2,2,0]],"input_normalized_masks":[0,192],"root_factor":4,"matrix_unit_84":"-P0 S7 S6/4, exact on all 256 columns","Schur_divisors":[44,84],"outputs":["coefficient in chosen active highest normalization","nonzero compact geometric comparison scalar does not affect vanishing"],"physical_reads":0}));
}
