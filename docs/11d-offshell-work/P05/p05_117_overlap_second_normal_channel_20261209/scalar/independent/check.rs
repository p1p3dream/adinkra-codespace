use std::{collections::BTreeMap,fs};
const P:i64=65521;
fn f(x:i64)->i64{x.rem_euclid(P)}
fn pw(mut x:i64,mut n:usize)->i64{let mut z=1;while n>0{if n&1!=0{z=f(z*x)}x=f(x*x);n/=2}z}
fn iv(x:i64)->i64{assert_ne!(f(x),0);pw(x,65519)}
fn fac(n:usize)->i64{(1..=n as i64).product()}
fn bin(n:i64,k:usize)->i64{(0..k).map(|i|n-i as i64).product::<i64>()/fac(k)}
fn sign(p:u32)->i64{1-2*(p%2) as i64}
fn lc(dx:usize,dy:usize,i:usize,j:usize,r:i64,c:i64,d:i64,q:i64)->i64{let mut sum=0;
 if i>dx||j>dy{return 0}for n in 0..=(dx-i).min(dy-j){sum=f(sum+f(bin(4-r-j as i64,n)*pw(q,n))*f(bin(r-i as i64-n as i64,dx-i-n)*pw(c,dx-i-n))%P*f(bin(4-r-j as i64-n as i64,dy-j-n)*pw(d,dy-j-n)));}
 f(sum*sign((dy+j) as u32)*iv(fac(i)*fac(j)))}
type Q=[[i64;5];5];
fn q(g:impl Fn(usize,usize)->i64)->Q{std::array::from_fn(|i|std::array::from_fn(|j|f(g(i,j))))}
fn mul(a:Q,b:Q)->Q{q(|i,j|(0..=i).flat_map(|k|(0..=j).map(move|l|a[k][l]*b[i-k][j-l])).sum())}
fn pow(a:Q,p:i64)->Q{
 let one=q(|i,j|i64::from(i+j==0));let mut z=one;assert_eq!(a[0][0],1);
 let mut n=a;n[0][0]=0;
 for _ in 0..p.max(0){z=mul(z,a);}
 if p<0{let mut inv=one;let mut term=one;for k in 1..=8{term=mul(term,n);inv=q(|i,j|inv[i][j]+sign(k)*term[i][j]);}for _ in 0..(-p){z=mul(z,inv);}}
 z
}
fn main(){
 let mut tests=0;let mut mutation=0;
 for (c,d,k) in [(3,5,-7),(-2,1,6),(0,0,2)]{
 let alpha=q(|i,j|match(i,j){(0,0)=>1,(1,0)=>c,_=>0});
 let beta=q(|i,j|match(i,j){(0,0)=>1,(0,1)=>-d,_=>0});
 let ab=mul(alpha,beta);
 let gam=q(|i,j|ab[i][j]-if (i,j)==(1,1){k}else{0});
 for r in 0..=4 {for ia in 0..=4 {for ja in 0..=4{
  let p=mul(pow(alpha,2*r-4+ja as i64-ia as i64),pow(gam,4-r-ja as i64));
  let d0=iv(fac(ia)*fac(ja));
  for x in ia..=4{for y in ja..=4{
   let want=f(p[x-ia][y-ja]*d0);assert_eq!(lc(x,y,ia,ja,r,c,d,k),want);tests+=1;
   mutation+=usize::from(lc(x,y,ia,ja,r,c,d,-k)!=want);
  }}
 }}}
 }
 assert!(mutation>0);
 // R=[[0,1],[0,0]], P=[[0,0],[1,0]]: their ordered actions differ on e0.
 let r=|(x,y):(i64,i64)|(y,0*x);let p=|(x,y):(i64,i64)|(0*y,x);
 assert_eq!(r(p((1,0))),(1,0));assert_eq!(p(r((1,0))),(0,0));
 // Univariate t^l times (1+qxy)^−2, independently convolved as polynomials in xy.
 for l in 0..=4usize {for v in [-5,1,2]{
  let t=q(|i,j|if j!=0{0}else{match i{0=>1,1=>-v*iv(3),2=>v*v*iv(5),_=>0}});
  let g=q(|i,j|if j!=0{0}else{match i{0=>1,1=>-2*v,2=>3*v*v,_=>0}});
  let a=mul(pow(t,l as i64),g);
  assert_eq!(a[1][0],f(-v*(2+l as i64*iv(3))));
  assert_eq!(a[2][0],f(v*v*(3+2*l as i64*iv(3)+l as i64*iv(5)+l as i64*(l as i64-1)*iv(18))));
 }}
 let mut logs=BTreeMap::<usize,(usize,usize,i64,i64,[i64;3])>::new();
 let paths:Vec<_>=std::env::args().skip(1).collect();
 for p in paths{for l in fs::read_to_string(p).unwrap().lines(){
  let (head,rest)=l.split_once(" sum=[").unwrap();let (arr,tail)=rest.split_once("] total=").unwrap();
  let tok:Vec<i64>=head.split_whitespace().map(|x|x.split_once('=').unwrap().1.parse().unwrap()).collect();
  let vals:Vec<i64>=arr.split(", ").map(|x|x.parse().unwrap()).collect();
  let tot:i64=tail.split_whitespace().next().unwrap().parse().unwrap();assert_eq!(f(vals.iter().sum()),tot);
  assert!(logs.insert(tok[0] as usize,(tok[1] as usize,tok[2] as usize,tok[3],tok[4],vals.try_into().unwrap())).is_none());
 }}
 let mut r=0;let sq=[1,-2,2,-2,2,-2,2,-2,2];let mut par=0;
 for i in 0..9{for j in i..9{
  if i==j {let (a,b,t,q,_)=logs[&r];assert_eq!((a,b,t,q),(i,j,0,sq[i]));r+=1;}
  else {let (a,b,t,q,u)=logs[&r];let (m,n,v,w,z)=logs[&(r+1)];assert_eq!((a,b,t,q),(i,j,1,sq[i]+sq[j]));assert_eq!((m,n,v,w),(i,j,-1,sq[i]+sq[j]));par+=usize::from(u==z);r+=2;}
 }}
 assert_eq!(logs.len(),81);assert_eq!(par,36);
 println!("PASS {tests} synthetic lc coefficient comparisons; wrong RP scalar sign rejected at {mutation}; 15 formal Taylor products, all 81 unique existing nodes and all 36 signed pairs match termwise");
}
