use std::{collections::BTreeMap as Map,fs};
type V=[i64;9];
const Q:V=[1,-2,2,-2,2,-2,2,-2,2];
const P:i64=65521;
fn r(x:i64)->i64{x.rem_euclid(P)}
fn inv(mut x:i64)->i64{assert_ne!(r(x),0);let(mut y,mut n)=(1,P-2);while n>0{if n&1!=0{y=r(y*x)}x=r(x*x);n>>=1}y}
fn v(terms:&[(usize,i64)])->V{std::array::from_fn(|i|terms.iter().filter(|&&(j,_)|j==i).map(|&(_,x)|x).sum())}
fn grid()->Vec<V>{
 let mut o=vec![];
 for i in 0..9{o.push(v(&[(i,1)]));}
 for i in 0..9{for j in i+1..9{for t in [-2,2,-3,3]{o.push(v(&[(i,1),(j,t)]));}}}
 for i in 0..9{for j in i+1..9{for k in j+1..9{for t in [-1,1]{for u in [-1,1]{o.push(v(&[(i,1),(j,t),(k,u)]));}}}}}
 assert_eq!(o.len(),489);o
}
fn cub(f:impl Fn(V)->i64,q:V,mixed:bool,triples:bool)->i64{
 let a:V=std::array::from_fn(|i|f(v(&[(i,1)])));
 let mut m=r((0..9).map(|i|r(15*a[i])*inv(r(q[i].pow(3)))).sum());
 let mut p=[[0i64;9];9];
 if mixed{for i in 0..9{for j in i+1..9{
  let b=|s:i64|{
   let e=r(r(f(v(&[(i,1),(j,s)]))+f(v(&[(i,1),(j,-s)])))*inv(2));
   r(r(e-a[i]-r(s.pow(6)*a[j]))*inv(s*s))
  };
  let d=r(r(b(3)-b(2))*inv(5));let c=r(b(2)-4*d);
  p[i][j]=c; p[j][i]=d;
  m=r(m+r(3*c)*inv(r(q[i].pow(2)*q[j]))+r(3*d)*inv(r(q[i]*q[j].pow(2))));
 }}}
 if triples{assert!(mixed);for i in 0..9{for j in i+1..9{for k in j+1..9{
  let mut z=0;
  for s in [-1,1]{for t in [-1,1]{z=r(z+f(v(&[(i,1),(j,s),(k,t)])));}}
  z=r(z*inv(4)-a[i]-a[j]-a[k]-p[i][j]-p[j][i]-p[i][k]-p[k][i]-p[j][k]-p[k][j]);
  m=r(m+z*inv(r(q[i]*q[j]*q[k])));
 }}}}
 r(r(-8*m)*inv(9*11*13))
}
fn do_test(e:V){
 let f=|z:V|r((0..9).map(|i|z[i].pow(e[i]as u32)).product());
 let ix:Vec<_>=(0..9).filter(|&i|e[i]!=0).collect();
 let goal=if e.iter().any(|&i|i%2!=0){0}else{
  let a=ix.iter().map(|&i|match e[i]{2=>1,4=>3,6=>15,_=>unreachable!()}*inv(r(Q[i].pow((e[i]/2)as u32)))).fold(1,|z,x|r(z*x));
  r(r(-8*a)*inv(9*11*13))
 };
 assert_eq!(cub(f,Q,true,true),goal);
}
fn many(i:usize,k:i64,e:&mut V)->usize{
 if i==8{e[i]=k;do_test(*e);return 1}
 let mut n=0;for j in 0..=k{e[i]=j;n+=many(i+1,k-j,e);}n
}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let g=grid();assert!(g.iter().all(|x|(0..9).map(|i|Q[i]*x[i]*x[i]).sum::<i64>()!=0));
 let q=|x:V|(0..9).map(|i|Q[i]*x[i]*x[i]).sum::<i64>();
 if a.get(1).map(String::as_str)==Some("--grid"){
  println!("node\tv0\tv1\tv2\tv3\tv4\tv5\tv6\tv7\tv8\tq");
  for(i,x)in g.into_iter().enumerate(){println!("{i}\t{}\t{}",x.map(|v|v.to_string()).join("\t"),q(x));}return;
 }
 let n=many(0,6,&mut [0;9]);assert_eq!(n,3003);
 let plant=|x:V|r(7*x[0].pow(6)+11*x[0].pow(4)*x[1].pow(2)+13*x[0].pow(2)*x[1].pow(4)+17*x[0].pow(2)*x[1].pow(2)*x[2].pow(2)+19*x[0].pow(5)*x[1]+23*x[0].pow(3)*x[1]*x[2].pow(2));
 let z=cub(plant,Q,true,true);assert_eq!(z,r(-752*inv(1287))); // 105−33/2+39/4−17/4 =94
 assert_ne!(z,cub(plant,Q.map(i64::abs),true,true));
 assert_ne!(z,cub(plant,Q,true,false));assert_ne!(z,cub(plant,Q,false,false));
 assert_ne!(z,cub(|x|plant(x.map(i64::abs)),Q,true,true));
 assert_eq!(cub(|x|r(q(x).pow(3)),Q,true,true),r(-8));
 println!("PASS 489 nonnull probes, 3003 homogeneous sextic monomials; four wrong-grid/metric/sign mutants; radial q³ mean −8");
 if a.len()>1{
  let mut data=Map::new();
  for l in fs::read_to_string(&a[1]).unwrap().lines(){
   let w:Vec<i64>=l.split('\t').map(|v|v.parse().unwrap()).collect();assert_eq!(w.len(),12);
   let ix=usize::try_from(w[0]).unwrap();let v:V=w[1..10].try_into().unwrap();
   assert_eq!(v,g[ix]);assert_eq!(w[10],q(v));assert!((0..P).contains(&w[11]));
   assert!(data.insert(v,w[11]).is_none());
  }
  assert_eq!(data.len(),489);
  let a=cub(|v|data[&v],Q,true,true);println!("scalar a3={a}, reciprocal coefficient with Gram fixed through order two={}",r(2*a+837));
 }
}
