use std::{collections::BTreeMap as Map,fs};
const Q:[i64;9]=[1,-2,2,-2,2,-2,2,-2,2];
const P:i64=65521;
type Node=(usize,usize,i64);
fn rem(x:i64)->i64{x.rem_euclid(P)}
fn inv(mut x:i64)->i64{assert_ne!(rem(x),0);let(mut z,mut n)=(1,P-2);while n>0{if n%2!=0{z=rem(z*x)}x=rem(x*x);n/=2}z}
fn grid()->Vec<Node>{(0..9).flat_map(|i|(i..9).flat_map(move|j|if i==j{vec![(i,j,0)]}else{vec![(i,j,-2),(i,j,2)]})).collect()}
fn cub(f:impl Fn(Node)->i64,q:[i64;9],mix:bool)->i64{
 let mut z=0;
 for i in 0..9{
  z=rem(z+3*rem(f((i,i,0)))*inv(q[i]*q[i]));
  if mix{for j in i+1..9{
   let m=rem(f((i,j,2))+f((i,j,-2))-2*f((i,i,0))-32*f((j,j,0)));
   z=rem(z+rem(m*inv(8))*inv(rem(q[i]*q[j])));
  }}
 }
 rem(z*rem(4*inv(99)))
}
fn h(i:u32)->i128{if(i.min(15-i)&5).count_ones()%2==0{1}else{-1}}
fn primitive(mut a:i128,mut b:i128)->(i128,i128){
 let(mut x,mut y)=(a.abs(),b.abs());while y!=0{(x,y)=(y,x%y);}
 a/=x;b/=x;if b<0{(-a,-b)}else{(a,b)}
}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let st=fs::read_to_string(&a[1]).unwrap();let mut ls=st.lines();
 assert_eq!(ls.next().unwrap(),"i\tj\tscale\tq\tradical4_mask\tnumerator_over_1024");
 let mut b=Map::<Node,Map<u16,i128>>::new();
 for l in ls{
  let f:Vec<i64>=l.split('\t').map(|z|z.parse().unwrap()).collect();assert_eq!(f.len(),6);
  let i=f[0]as usize;let j=f[1]as usize;let t=f[2];assert_eq!(f[3],Q[i]+t*t*Q[j]);
  let w=u16::try_from(f[4]).unwrap();assert_eq!(w.count_ones(),4);assert_ne!(f[5],0);
  assert!(b.entry((i,j,t)).or_default().insert(w,i128::from(f[5])).is_none());
 }
 assert_eq!(b.len(),81);
 let mut norm=None;
 for (i,j,t) in grid(){
  let q=Q[i]+t*t*Q[j];assert_ne!(q,0);
  let d=&b[&(i,j,t)];
  let n:i128=d.iter().map(|(&w,&a)|a*d.get(&w.reverse_bits()).copied().unwrap_or(0)*(0..16).filter(|&k|w>>k&1!=0).map(h).product::<i128>()).sum();
  let c=primitive(n,1024i128.pow(2)*i128::from(q*q));
  if let Some(x)=norm{assert_eq!(c,x);}else{norm=Some(c);}
 }
 let n=norm.unwrap();println!("PASS 81 nodes, {} masks, tr_norm(K²)={}/{}",b.values().map(Map::len).sum::<usize>(),n.0,n.1);
 let plant=|(i,j,t):Node|{let mut x=[0i64;9];x[i]=1;if i!=j{x[j]=t;}
  5*x[0].pow(4)+7*x[0].pow(2)*x[1].pow(2)+11*x[0].pow(3)*x[1]+13*x[3].pow(2)*x[8].pow(2)
 };
 assert_eq!(cub(plant,Q,true),rem(33*inv(99)));
 assert_ne!(cub(plant,Q,true),cub(plant,Q.map(i64::abs),true));
 assert_ne!(cub(plant,Q,true),cub(plant,Q,false));
 assert_ne!(cub(plant,Q,true),cub(|(i,j,t)|plant((i,j,t.abs())),Q,true));
 println!("PASS planted mixed-sign quartic, odd cross cancellation; wrong metric, wrong sign node, omitted mixed all rejected");
 if a.len()>2{
  // Input file: i<TAB>j<TAB>t<TAB>p_mod_65521. p includes bank /1024
  // and both spectator denominators/signs; excludes four-left 1/16, radius q factor.
  let mut x=Map::new();
  for l in fs::read_to_string(&a[2]).unwrap().lines(){
   let v:Vec<i64>=l.split('\t').map(|u|u.parse().unwrap()).collect();assert_eq!(v.len(),4);
   assert!((0..P).contains(&v[3]));assert!(x.insert((v[0]as usize,v[1]as usize,v[2]),v[3]).is_none());
  }
  assert_eq!(x.len(),81);assert!(grid().iter().all(|k|x.contains_key(k)));
  let p=cub(|k|x[&k],Q,true);
  let norm=rem(rem(n.0 as i64)*inv(n.1 as i64));
  let trace=rem(-p*inv(8));let b3=rem(trace*inv(norm));
  println!("quartic mean={p}; trace={trace}; b3={b3}; signed one-edge {}; reciprocal {}",rem(-2*b3),rem(-4*b3));
 }
}
