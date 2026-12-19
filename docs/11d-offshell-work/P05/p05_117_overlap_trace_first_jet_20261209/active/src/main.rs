use std::{collections::BTreeMap,fs};
use num_bigint::BigInt;
use num_rational::BigRational as Q;
use serde_json::{Value,json};
#[allow(dead_code)]
mod factors {
 include!("factors.rs");
 pub fn right(i:usize,u:u8)->Option<(u8,i64)>{g(i,u)}
 pub fn parity(n:u32)->i64{s(n)}
 pub fn hh(i:usize)->i64{sg(i)}
}
use factors::*;
type Addr=(u32,u8,u16);
fn bi(a:i64)->BigInt{a.into()}
fn main(){
 let argv:Vec<_>=std::env::args().collect();
 let det:Value=serde_json::from_slice(&fs::read(&argv[1]).unwrap()).unwrap();
 let mut dst=BTreeMap::<Addr,Q>::new();
 for x in det["literal_read"].as_array().unwrap(){let a=(x[0].as_u64().unwrap() as u32,x[1].as_u64().unwrap() as u8,x[2].as_u64().unwrap() as u16);
 assert!(dst.insert(a,Q::new(x[3].as_str().unwrap().parse().unwrap(),x[4].as_str().unwrap().parse().unwrap())).is_none());}
 assert_eq!(dst.len(),44);
 let raw=fs::read(&argv[2]).unwrap();assert_eq!(&raw[..8],b"SQPGATE1");
 let ga=|v:usize,i:usize,j:usize|{let p=72+2*(1024*v+32*i+j);i16::from_le_bytes([raw[p],raw[p+1]]) as i64};
 let mut all=vec![];
 for v in [0,2,3,4,5,7,8,9,10]{
 let mut upper=BTreeMap::<Addr,Q>::new();let mut lower=BTreeMap::<Addr,Q>::new();
 for (&(r,uo,mo),c) in &dst {for i in 0..16{for j in 0..16{
  let bit=1<<i;let mi=mo^bit;
  let z=parity((mi&(bit-1)).count_ones());
  let a=ga(v,i,j);let at=ga(v,j,i);
  // inverse pullback upper θ_act,j ∂rad,i: right g_(15-j) P times W_i.
  if mo&bit!=0&&a!=0 {
   let ui=uo^(1<<j.min(15-j));
   if let Some((out,g))=right(15-j,ui){assert_eq!(out,uo);
   *upper.entry((r,ui,mi)).or_default()+=c*Q::new(bi(-a*z*g*parity(ui.count_ones())),bi(2*hh(j)));}
  }
  // inverse pullback lower −δ θrad,i ∂act,j: −δ P g_j times I_i.
  if mo&bit==0&&at!=0 {
   let ui=uo^(1<<j.min(15-j));
   if let Some((out,g))=right(j,ui){assert_eq!(out,uo);
   *lower.entry((r,ui,mi)).or_default()+=c*Q::new(bi(-at*z*g*parity(uo.count_ones())),bi(2));}
  }
 }}}
 let pack=|m:BTreeMap<Addr,Q>|m.into_iter().filter(|(_,v)|v.numer()!=&bi(0)).map(|((r,u,m),w)|json!([r,u,m,w.numer().to_string(),w.denom().to_string()])).collect::<Vec<_>>();
 let (a,b)=(pack(upper),pack(lower));println!("raw slot {v}: upper {} lower {}",a.len(),b.len());
 all.push(json!({"raw_slot":v,"upper":a,"lower_delta_coefficient":b}));
 }
 fs::write(&argv[3],serde_json::to_vec(&json!({"schema":"p05-tracejet-L44-single-mixed-letter-transpose-v1","left_trace":"ordinary trace divided by 256","target_rows":44,"keys":"r_lambda, u_right, packed_m, numerator, denominator","axes":all})).unwrap()).unwrap();
}
