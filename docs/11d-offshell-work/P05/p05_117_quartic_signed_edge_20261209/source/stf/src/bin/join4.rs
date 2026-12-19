use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use serde_json::{json,Value};
use std::{collections::BTreeMap,fs};
type Vec9=[i64;9];
fn e(i:usize)->Vec9{std::array::from_fn(|j|i64::from(j==i))}
fn f(n:i64,d:i64)->Q{Q::new(n.into(),d.into())}
fn z(v:&Value)->Z{v.as_str().unwrap().parse().unwrap()}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 assert_eq!(a.len(),3);
 let q=[1,-2,2,-2,2,-2,2,-2,2];
 let grid=fs::read_to_string(&a[1]).unwrap();
 let mut ordered=Vec::new();
 for (n,l) in grid.lines().skip(1).enumerate(){
   let v:Vec<i64>=l.split('\t').map(|u|u.parse().unwrap()).collect();
   let w:Vec9=v[1..10].try_into().unwrap();
   assert_eq!(v[0],n as i64);assert_eq!(v[10],w.iter().zip(q).map(|(x,y)|x*x*y).sum::<i64>());ordered.push((w,v[10]));
 }
 assert_eq!(ordered.len(),489);
 let mut nodes=BTreeMap::new();
 let mut seen=std::collections::BTreeSet::new();
 let mut denom=None;
 for l in fs::read_to_string(&a[2]).unwrap().lines(){
   let v:Value=serde_json::from_str(l).unwrap();
   let id=v["node"].as_u64().unwrap() as usize;assert!(seen.insert(id));
   let (w,q)=ordered[id];let claimed:Vec<_>=v["coordinate"].as_array().unwrap().iter().map(|x|x.as_i64().unwrap()).collect();assert_eq!(w.as_slice(),claimed.as_slice());assert_eq!(v["q"].as_i64(),Some(q));
   let den=z(&v["denominator"]);assert!(den>0.into());assert_eq!(denom.get_or_insert(den.clone()),&den);
   let g:Vec<_>=v["groups"].as_array().unwrap().iter().map(|x|Q::new(z(x),den.clone())).collect();assert_eq!(g.len(),5);assert!(nodes.insert(w,g).is_none());
 }
 assert_eq!(nodes.len(),489);
 let mut used=std::collections::BTreeSet::new();
 let mut val=|w:Vec9,k:usize|{used.insert(w);nodes[&w][k].clone()};
 let mut groups=vec![];
 for k in 0..5 {
  let a:Vec<_>=(0..9).map(|i|val(e(i),k)).collect();
  let mut c: BTreeMap<(usize,usize),Q>=BTreeMap::new();
  for i in 0..9{for j in i+1..9{
    let mut b=vec![];
    for s in [2i64,3]{
      let mut w=e(i);w[j]=s;let v=val(w,k);
      w[j]=-s;let v=v+val(w,k);
      b.push((v*f(1,2)-&a[i]-&a[j]*f(s.pow(6),1))*f(1,s*s));
    }
    let ji=(&b[1]-&b[0])*f(1,5);let ij=&b[0]-&ji*f(4,1);
    c.insert((j,i),ji);c.insert((i,j),ij);
  }}
  let mut sum=f(0,1);
  for i in 0..9{sum+=&a[i]*f(15,q[i].pow(3));}
  for (&(i,j),v) in &c{sum+=v*f(3,q[i]*q[i]*q[j]);}
  for i in 0..9{for j in i+1..9{for h in j+1..9{
    let mut s=f(0,1);
    for b in [-1,1]{for d in [-1,1]{let mut w=e(i);w[j]=b;w[h]=d;s+=val(w,k)*f(1,4);}}
    for t in [i,j,h]{s-=&a[t];for u in [i,j,h]{if t!=u{s-=&c[&(t,u)];}}}
    sum+=s*f(1,q[i]*q[j]*q[h]);
  }}}
  groups.push(sum*f(-8,9*11*13));
 }
 assert_eq!(used.len(),489);
 let trace:Q=groups.iter().cloned().sum();
 println!("{}",json!({"nodes":489,"trace_K_M4":trace.to_string(),"b4":(trace*f(1,7)).to_string(),"groups":groups.iter().map(ToString::to_string).collect::<Vec<_>>()}));
}
