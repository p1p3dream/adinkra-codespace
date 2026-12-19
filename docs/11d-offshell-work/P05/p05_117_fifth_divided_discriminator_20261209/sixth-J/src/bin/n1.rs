use std::{fs,collections::{BTreeMap as B,BTreeSet as S}};
use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use serde_json::{Value as V,json};
fn q(a:i64,b:i64)->Q{Q::new(a.into(),b.into())}
fn us(v:&V)->usize{v.as_u64().unwrap()as usize}
fn z(v:&V)->Z{v.as_str().unwrap().parse().unwrap()}
fn main(){
let a:Vec<_>=std::env::args().collect();
let w:B<usize,Q>=fs::read_to_string(&a[1]).unwrap().lines().map(|l|{let p:Vec<i64>=l.split_whitespace().map(|s|s.parse().unwrap()).collect();(p[0]as usize,q(p[1],p[2]))}).collect();
let mut tot:B<(usize,usize),Q>=B::new();let mut seen=S::new();
for p in &a[2..]{for l in fs::read_to_string(p).unwrap().lines(){let v:V=serde_json::from_str(l).unwrap();let i=us(&v["axis"]);assert!(seen.insert(i));let d=z(&v["denominator"]);let mut c=S::new();
for x in v["terms"].as_array().unwrap(){let ix=[us(&x[0]),us(&x[1]),us(&x[2]),us(&x[3])];assert!(c.insert(ix));let l=ix[2]+ix[3];assert!(l<=2);
*tot.entry((ix[0],l)).or_default()+=&w[&i]*Q::new(z(&x[4]),d.clone());}
assert_eq!(c.len(),50);}}
assert_eq!(seen,w.keys().copied().collect());let sum:Q=tot.values().cloned().sum();assert_eq!(sum,q(0,1));
let fix:Q=tot.iter().map(|(&(_,l),v)|v*q(36+2*l as i64,3)).sum();
println!("{}",json!({"old_trace":sum.to_string(),"n1_trace":fix.to_string(),"order_and_spectator_subtotals":tot.iter().map(|(&(k,l),v)|json!([k,l,v.to_string()])).collect::<Vec<_>>() }));
}
