use std::{collections::BTreeMap as Map,fs};
use num_rational::BigRational as R;
use serde_json::json;
fn r(n:i64,d:i64)->R{R::new(n.into(),d.into())}
fn parse(x:&[&str],p:usize)->R {R::new(x[p].parse().unwrap(),x[p+1].parse().unwrap())}
fn main(){
 let names=["I","K","Omega","J","U"];let idx=|x:&str|names.iter().position(|y|*y==x).unwrap();
 let mut e:[Map<(usize,usize),R>;5]=std::array::from_fn(|_|Map::new());
 let mut d:[Map<(usize,usize),R>;5]=std::array::from_fn(|_|Map::new());
 for (f,tab) in [("universal-even.tsv",&mut e),("universal-even-dual.tsv",&mut d)] {
  for l in fs::read_to_string(f).unwrap().lines().skip(1){
   let s:Vec<_>=l.split('\t').collect();assert!(tab[idx(s[0])].insert((s[1].parse().unwrap(),s[2].parse().unwrap()),parse(&s,3)).is_none());
  }
 }
 type Addr=(usize,usize,usize);
 let mut c:[Map<Addr,R>;5]=std::array::from_fn(|_|Map::new());
 let mut a:[[Map<Addr,R>;5];2]=std::array::from_fn(|_|std::array::from_fn(|_|Map::new()));
 let mut phased=0;
 for l in fs::read_to_string("universal-upper.tsv").unwrap().lines().skip(1){
  let s:Vec<_>=l.split('\t').collect();assert_eq!(s[6].parse::<i128>().unwrap(),-s[8].parse::<i128>().unwrap());phased+=1;
  if s[2]!="5"{continue}
  let k=usize::from(s[1]=="rev");let norm=parse(&s,6);
  let z=(s[3].parse().unwrap(),s[4].parse().unwrap(),s[5].parse().unwrap());
  assert!(a[k][idx(s[0])].insert(z,norm).is_none());
 }
 for l in fs::read_to_string("universal-charge-dual.tsv").unwrap().lines().skip(1){
  let s:Vec<_>=l.split('\t').collect();
  assert!(c[idx(s[0])].insert((16+s[1].parse::<usize>().unwrap(),s[2].parse().unwrap(),s[3].parse().unwrap()),parse(&s,4)).is_none());
 }
 fn dot<K: Ord>(x:&Map<K,R>,y:&Map<K,R>)->R{x.iter().filter_map(|(k,v)|y.get(k).map(|b|v*b)).sum::<R>()}
 let mut even=vec![];
 for i in 0..5{for j in 0..5{let u=dot(&d[i],&e[j]);assert_eq!(u,r(i64::from(i==j),1));even.push(u.to_string());}}
 let mut charge=vec![];
 for b in 0..2{for i in 0..5{for j in 0..5{
  let u=dot(&c[i],&a[b][j]);let expect=if i!=0&&i==j{if b==0{1}else{-1}}else{0};
  assert_eq!(u,r(expect,1));charge.push(u.to_string());
 }}}
 let forced=[r(-1,7),r(6,49),r(-5,539),r(5,1274),r(-1,49)];
 for i in 0..5{
  let tr=(0..5).map(|j|&forced[j]*dot(&d[i],&e[j])).sum::<R>();assert_eq!(tr,forced[i]);
  let omission=(0..5).filter(|&k|k!=i).map(|j|&forced[j]*dot(&d[i],&e[j])).sum::<R>();
  assert_ne!(omission,tr);
  let flipped=(0..5).map(|j|&forced[j]*r(if i==j{-1}else{1},1)*dot(&d[i],&e[j])).sum::<R>();assert_eq!(flipped,-tr);
 }
 println!("{}",json!({"schema":"sixth-repair-dual-independent-controls","even_identity":even,"charge_forward_and_reverse":charge,"checked_paired_phase_rows":phased,"forced_K_square_channels":forced.map(|r|r.to_string()),"all_5_even_omissions_flips_detected":true}));
}
