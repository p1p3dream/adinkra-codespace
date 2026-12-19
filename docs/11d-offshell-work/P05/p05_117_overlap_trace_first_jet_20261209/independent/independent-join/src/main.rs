use serde_json::Value;
use std::{collections::{BTreeMap,BTreeSet},fs};
const P:i64=65521;
type K=(i64,i64,i64,i64,i64,i64,i64);
fn r(x:i64)->i64{x.rem_euclid(P)}
fn dec(s:&str)->i64{
 let mut z=0;
 for c in s.bytes().filter(|&c|c!=b'-'){assert!(c.is_ascii_digit());z=r(10*z+i64::from(c-b'0'));}
 if s.starts_with('-'){r(-z)}else{z}
}
fn inverse(mut x:i64)->i64{
 assert_ne!(x,0);let(mut e,mut y)=(P-2,1);
 while e!=0{if e&1!=0{y=r(y*x);}e>>=1;x=r(x*x);}y
}
fn frac(n:&str,d:&str)->i64{r(dec(n)*inverse(dec(d)))}
fn i(v:&Value)->i64{v.as_i64().unwrap()}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let b:Value=serde_json::from_slice(&fs::read(&a[1]).unwrap()).unwrap();
 let mut vals=BTreeMap::<K,i64>::new();
 let mut base=BTreeMap::new();
 for l in fs::read_to_string(&a[2]).unwrap().lines(){
  let v:Vec<_>=l.split('\t').collect();assert_eq!(v.len(),9);
  let x:Vec<i64>=v[..7].iter().map(|o|o.parse().unwrap()).collect();
  let k=(x[0],x[1],x[2],x[3],x[4],x[5],x[6]);let q=frac(v[7],v[8]);
  assert!(vals.insert(k,q).is_none());
  if k.5==0&&k.6==0{
   if let Some(z)=base.insert((k.1,k.2,k.3,k.4),q){assert_eq!(z,q);}
  }
 }
 let mut used=BTreeSet::new();let mut extra=BTreeSet::new();let mut total=[0;7];let mut offs=0;let mut ee=0;
 let branches=[
 ("Dd_theta_theta_half",1,0,0,1),("Dd_theta_lambda",1,1,0,1),("Dd_lambda_lambda",1,2,0,1),
 ("Du_theta_theta_sym_half",0,0,0,1),("Du_thetaDown_lambdaUp",0,0,1,-1),
 ("Du_thetaUp_lambdaDown",0,1,0,1),("Du_lambda_lambda",0,1,1,-1)];
 let mut offset_base0=0;
 for (j,axis) in b["axes"].as_array().unwrap().iter().enumerate(){
  let ax=i(&axis["axis"]);assert_eq!(ax,j as i64);
  let alpha=i(&axis["square"]);assert_eq!(alpha,[1,-2,2,-2,2,-2,2,-2,2][j]);
  let w=r(r(-2)*inverse(r(9*alpha)));
  assert_eq!(w,r(r(i(&axis["sphere_weight"]["num"]))*inverse(r(i(&axis["sphere_weight"]["den"])))));
  let mut sum=[0;7];let mut off=0;
  for (n,(name,k,x,y,sgn)) in branches.iter().enumerate(){
   for z in axis[*name].as_array().unwrap(){
    let(r0,u,m)=(i(&z[0]),i(&z[1]),i(&z[2]));
    let c=frac(z[3].as_str().unwrap(),z[4].as_str().unwrap());
    let key=(ax,*k,r0,u,m,*x,*y);
    let f=vals.get(&key).expect("missing branch key");
    used.insert(key);
    sum[n]=r(sum[n]+sgn*c*f);
    if n==6{
     let ka=(0,r0,u,m);
     let f0=base.get(&ka).expect("missing F0 slot for pure lambda ordered offset");
     extra.insert(ka);
     off=r(off-2*alpha*c*f0);
     if j==0{offset_base0=r(offset_base0+c*f0);}
    }
   }
   total[n]=r(total[n]+w*sum[n]);
  }
  offs=r(offs+w*off);
  println!("axis {ax} square {alpha} weight {w} branches {sum:?} offset {off}");
 }
 for z in b["euler_4_plus_raw_theta"].as_array().unwrap(){
  let(r0,u,m)=(i(&z[0]),i(&z[1]),i(&z[2]));
  let c=frac(z[3].as_str().unwrap(),z[4].as_str().unwrap());
  ee=r(ee+c*base[&(0,r0,u,m)]);
 }
 assert_eq!(used.len(),vals.len());
 assert_eq!(offs,r(4*offset_base0));
 let theta_euler=r(ee-4*offset_base0);
 let corrected_euler_route=r(ee+(1..=9).map(|_|r(-theta_euler*inverse(9))).sum::<i64>());
 assert_eq!(corrected_euler_route,offs);
 let f1=r(total[..3].iter().sum());
 let f0=r(total[3..].iter().sum::<i64>()+offs);
 let plus=r(f0+f1);let minus=r(f0-f1);
 println!("covered all {} Taylor keys; {} distinct base offset addresses",vals.len(),extra.len());
 println!("weighted branch residues {total:?}; ordered lambda offset {offs}; F0 {f0}; F1 {f1}; full Euler check channel {ee}");
 println!("native z=+delta {plus}; mutation z=-delta {minus}; missing lambda offset {}; flipped xy/lambda-up {}; ",r(plus-offs),r(plus-2*(total[4]+total[6])));
}
