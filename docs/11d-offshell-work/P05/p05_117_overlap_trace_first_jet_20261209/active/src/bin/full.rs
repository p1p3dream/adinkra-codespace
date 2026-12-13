use std::{collections::BTreeMap,fs};
use num_bigint::BigInt;
use num_rational::BigRational as Q;
use serde_json::{Value,json};
#[allow(dead_code)]
mod f {include!("../factors.rs"); pub fn g0(i:usize,u:u8)->Option<(u8,i64)>{g(i,u)} pub fn p(n:u32)->i64{s(n)} pub fn h0(i:usize)->i64{sg(i)}}
use f::*;
type Addr=(i64,u8,u16);
type Bank=BTreeMap<Addr,Q>;
type M=[[i64;16];16];
type R=(usize,usize,bool,i64,i64,i64);
fn bi(a:i64)->BigInt{a.into()}
fn rails(a:&M,up:bool)->Vec<R>{
 let mut z=vec![];for i in 0..16{for j in 0..16{
 let x=if up{a[j][i]}else{a[i][j]};
 if x!=0{z.push(if up{(j,i,false,1,x,2)}else{(15-j,i,true,-1,x,2*h0(j))});}
 }}z
}
fn rad(r:R,m:u16)->Option<(u16,i64)>{
 let bit=1<<r.1;if (m&bit!=0)!=r.2{return None}
 let q=m^bit;Some((q,p((q&(bit-1)).count_ones())))
}
fn add(z:&mut Bank,a:Addr,w:Q){if (0..=4).contains(&a.0){*z.entry(a).or_default()+=w;}}
fn one(dst:&Bank,rr:&[R],shift:i64)->Bank{
 let mut z=Bank::new();
 for (&(r,u,m),c) in dst{for &a in rr{if let Some((mi,sa))=rad(a,m){
  let ui=u^(1<<a.0.min(15-a.0));
  if let Some((o,g))=g0(a.0,ui){assert_eq!(o,u);add(&mut z,(r+shift,ui,mi),c*Q::new(bi(a.3*a.4*sa*g*p(ui.count_ones())),bi(a.5)));}
 }}}
 z
}
fn two(z:&mut Bank,dst:&Bank,rr:&[R],ss:&[R]){
 for (&(r,u,m),c) in dst{for &a in rr{if let Some((m1,sa))=rad(a,m){for &b in ss{if let Some((mi,sb))=rad(b,m1){
   let n=-a.4*b.4*sa*sb;let d=2*a.5*b.5;
   if a.0+b.0==15 {add(z,(r,u,mi),c*Q::new(bi(n*h0(a.0)),bi(d)));}
   let u1=u^(1<<a.0.min(15-a.0));let ui=u1^(1<<b.0.min(15-b.0));
   if let (Some((oa,ga)),Some((ob,gb)))=(g0(a.0,u1),g0(b.0,ui)){assert_eq!((oa,ob),(u,u1));
    add(z,(r,ui,mi),c*Q::new(bi(n*a.3*b.3*ga*gb),bi(d)));}
 }}}}}
}
fn pack(m:Bank)->Vec<Value>{m.into_iter().filter(|(_,v)|v.numer()!=&bi(0)).map(|((r,u,m),w)|json!([r,u,m,w.numer().to_string(),w.denom().to_string()])).collect()}
fn main(){
 let argv:Vec<_>=std::env::args().collect();
 let det:Value=serde_json::from_slice(&fs::read(&argv[1]).unwrap()).unwrap();let mut dst=Bank::new();
 for x in det["literal_read"].as_array().unwrap(){
 let a=(x[0].as_i64().unwrap(),x[1].as_u64().unwrap() as u8,x[2].as_u64().unwrap() as u16);
 assert!(dst.insert(a,Q::new(x[3].as_str().unwrap().parse().unwrap(),x[4].as_str().unwrap().parse().unwrap())).is_none());}
 assert_eq!(dst.len(),44);
 let raw=fs::read(&argv[2]).unwrap();assert_eq!(&raw[..8],b"SQPGATE1");
 let ga=|v:usize,i:usize,j:usize|{let p=72+2*(1024*v+32*i+j);i16::from_le_bytes([raw[p],raw[p+1]]) as i64};
 let ax:Vec<_>=std::iter::once((0,0,0)).chain((2..6).flat_map(|v|[(v,v+5,-2),(v,v+5,2)])).collect();
 let mats:Vec<M>=ax.iter().map(|&(v,w,f)|std::array::from_fn(|i|std::array::from_fn(|j|ga(v,i,j)+f*ga(w,i,j)))).collect();
 let mut out=vec![];
 for (axis,a) in mats.iter().enumerate(){
 let sq=(0..16).map(|k|a[0][k]*a[k][0]).sum::<i64>();assert_ne!(sq,0);
 for (q,b) in mats.iter().enumerate(){for i in 0..16{for j in 0..16{
 assert_eq!((0..16).map(|k|a[i][k]*b[k][j]+b[i][k]*a[k][j]).sum::<i64>(),if axis==q&&i==j{2*sq}else{0});
 }}}
 let d=rails(a,false);let u=rails(a,true);
 let mut dd=Bank::new();let mut du=Bank::new();
 two(&mut dd,&dst,&d,&d);two(&mut du,&dst,&d,&u);two(&mut du,&dst,&u,&d);
 let (dd,du)=(pack(dd),pack(du));
 let dt_dl=pack(one(&dst,&d,1));let dt_ul=pack(one(&dst,&d,-1));let ut_dl=pack(one(&dst,&u,1));
 let shifted=|sh:i64|pack(dst.iter().filter(|((r,_,_),_)|(0..=4).contains(&(*r+sh))).map(|(&(r,u,m),v)|((r+sh,u,m),v.clone())).collect());
 println!("axis {axis} square {sq} theta dd/du {}/{} cross dd {} cross du {}/{}",dd.len(),du.len(),dt_dl.len(),dt_ul.len(),ut_dl.len());
 out.push(json!({"axis":axis,"square":sq,"source_axis":ax[axis],"sphere_weight":{"num":if sq>0{-2}else{2},"den":9*sq.abs()},"Dd_theta_theta_half":dd,"Du_theta_theta_sym_half":du,"Dd_theta_lambda":dt_dl,"Du_thetaDown_lambdaUp":dt_ul,"Du_thetaUp_lambdaDown":ut_dl,"Dd_lambda_lambda":shifted(2),"Du_lambda_lambda":shifted(0)}));
 }
 let euler=pack(dst.into_iter().map(|((r,u,m),v)|((r,u,m),v*bi(12+(16-m.count_ones()) as i64))).collect());
 fs::write(&argv[3],serde_json::to_vec(&json!({"schema":"p05-tracejet-L44-full-first-normal-stencil-v1","axis_convention":"source_axis=[raw slot, paired raw slot, paired factor]; A^2=square","theta_pair_convention":"ordinary left trace/256; theta-only bank uses ordered derivation composition; separate one-slot subtraction","lambda_join":"literal commuting replacements; r input shifted; no half for theta/lambda cross; lambda-only Dd is half Dlambda^2, Du is sym half","plus_minus":"angles have sign squared; use signed source and geometric delta; F1 at z_fixed=-delta needs minus conversion","address":"r_input,u,m,num,den","euler_4_plus_raw_theta":euler,"axes":out})).unwrap()).unwrap();
}
