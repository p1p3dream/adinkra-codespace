use std::collections::BTreeSet as S;
type W=[i32;5];
fn p(w:W)->S<W>{
 let mut s=S::new();
 if w[4]>0 {s.insert(w);}
 for i in 0..5{for n in [-2,2]{
  let mut v=w;v[i]+=n;
  if v[4]>=0 && v.windows(2).all(|a|a[0]>=a[1]){s.insert(v);}
 }}
 s
}
fn parse(s:&str)->W{s.split(',').map(|x|x.parse().unwrap()).collect::<Vec<_>>().try_into().unwrap()}
fn main(){
 let st=[[10,4,0,0,0],[11,3,1,1,1],[10,2,2,2,0]];
 let mut exp=S::new();
 for (i,w) in st.into_iter().enumerate(){
  let mut t=w;t[0]+=2;
  for m in p(w).into_iter().filter(|&m|m!=t){for v in p(m){exp.insert(([44,128,84][i],m,v));}}
 }
 let mut got=S::new();let mut yes=S::new();let mut all=S::new();let mut nr=0;let mut hmax=0;
 for l in std::fs::read_to_string("routes.tsv").unwrap().lines().skip(1){
  let c:Vec<_>=l.split('\t').collect();let (m,v)=(parse(c[1]),parse(c[2]));assert!(got.insert((c[0].parse().unwrap(),m,v)));
  let h=v[0]/2+10;assert_eq!(c[4].parse::<i32>().unwrap(),h);hmax=hmax.max(h);
  let mut label="automatic_zero_in_C".to_string();
  for(i,w) in st.into_iter().enumerate(){if v[1..]==w[1..] && v[0]>=w[0]{label=format!("{}[start+{}]",[44,128,84][i],(v[0]-w[0])/2);}}
  assert_eq!(label,c[5]);if label!="automatic_zero_in_C"{yes.insert(v);nr+=1;}all.insert(v);
 }
 assert_eq!(exp,got);assert_eq!((got.len(),all.len(),nr,yes.len()),(72,44,14,4));
 println!("PASS routes={} coefficient_types={} matched_incidences={} matched_types={yes:?} unmatched={} hmax={hmax}",got.len(),all.len(),nr,all.len()-yes.len());
}
