use std::ops::{Add,Sub,Mul,Div,Neg};
#[derive(Clone,Copy,Eq,PartialEq,Debug)]
struct Q(i128,i128);
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();b=b.abs();while b!=0{(a,b)=(b,a%b);}a}
impl Q {fn new(a:i128,b:i128)->Self{assert_ne!(b,0);let d=gcd(a,b)*b.signum();Self(a/d,b/d)}}
impl From<i128> for Q{fn from(x:i128)->Self{Self(x,1)}}
impl Add for Q{type Output=Self;fn add(self,b:Self)->Self{Q::new(self.0*b.1+b.0*self.1,self.1*b.1)}}
impl Neg for Q{type Output=Self;fn neg(self)->Self{Self(-self.0,self.1)}}
impl Sub for Q{type Output=Self;fn sub(self,b:Self)->Self{self+(-b)}}
impl Mul for Q{type Output=Self;fn mul(self,b:Self)->Self{Q::new(self.0*b.0,self.1*b.1)}}
impl Div for Q{type Output=Self;fn div(self,b:Self)->Self{Q::new(self.0*b.1,self.1*b.0)}}
impl PartialOrd for Q{fn partial_cmp(&self,b:&Self)->Option<std::cmp::Ordering>{(self.0*b.1).partial_cmp(&(b.0*self.1))}}
type W=[i128;4];
fn cas(w:W)->i128{
 let s=(0..4).map(|i|w[i]*(w[i]+14-4*i as i128)).sum::<i128>();assert_eq!(s%4,0);s/4
}
fn dim(w:W)->i128{
 let n=|w:W|{let x=std::array::from_fn::<_,4,_>(|i|w[i]+7-2*i as i128);
 let t=(0..4).map(|i|x[i]*(0..i).map(|j|x[j]*x[j]-x[i]*x[i]).product::<i128>()).product::<i128>();t};
 assert_eq!(n(w)%n([0;4]),0);n(w)/n([0;4])
}
fn main(){
 let t=[4,4,2,0];
 let mut g:Vec<W>=(0..16).map(|m|std::array::from_fn(|i|t[i]+if m>>i&1==0{-1}else{1})).filter(|w|w[3]>=0&&w.windows(2).all(|w|w[0]>=w[1])).collect();
 g.sort();
 let cs:Vec<_>=g.iter().copied().map(cas).collect();
 let ds:Vec<_>=g.iter().copied().map(dim).collect();
 let rhs:Vec<_>=g.iter().enumerate().map(|(i,_)|4*ds[i]*(9+cas(t)-cs[i])).collect();
 println!("top {t:?} dimension {} Casimir {}",dim(t),cas(t));
 println!("nodes {g:?} dims {ds:?} c {cs:?} moment differences {rhs:?}");
 assert_eq!(ds.iter().sum::<i128>(),16*dim(t));
 let mut es=vec![];
 for i in 0..g.len(){for j in i+1..g.len(){if (0..4).map(|r|(g[i][r]-g[j][r]).abs()).sum::<i128>()==2{es.push((i,j));}}}
 let k=es.len();let z=0.into();let mut a:Vec<Vec<Q>>=(0..g.len()).map(|i|{
   es.iter().map(|&(u,v)|if i==u{(cs[v]-cs[u]).into()}else if i==v{(cs[u]-cs[v]).into()}else{z}).chain([rhs[i].into()]).collect()
 }).collect();
 let mut pi=vec![];
 for j in 0..k{if let Some(i)=(pi.len()..a.len()).find(|&i|a[i][j]!=z){
  let i0=pi.len();a.swap(i,i0);let d=a[i0][j];for x in &mut a[i0]{*x=*x/d;}
  for i in 0..a.len(){if i==i0{continue;}let c=a[i][j];for r in 0..=k{a[i][r]=a[i][r]-c*a[i0][r];}}
  pi.push(j);
 }}
 let remain:Vec<_>=(0..k).filter(|j|!pi.contains(j)).collect();assert_eq!(remain.len(),2);
 let mut b=vec![[z;3];k];
 for (i,&j) in pi.iter().enumerate(){b[j]=[a[i][k],-a[i][remain[0]],-a[i][remain[1]]];}
 for (i,&j) in remain.iter().enumerate(){b[j][i+1]=1.into();}
 println!("edges {es:?}, free {:?}",remain.iter().map(|&j|es[j]).collect::<Vec<_>>());
 let loops:Vec<_>=(0..g.len()).map(|i|{
 let mut res=[(9*ds[i]).into(),z,z];for (j,&(u,v)) in es.iter().enumerate(){if i==u||i==v{for p in 0..3{res[p]=res[p]-b[j][p];}}}res
 }).collect();
 let vars:Vec<_>=b.iter().chain(&loops).copied().collect();
 let val=|f:[Q;3],x,y| f[0]+x*f[1]+y*f[2];
 let mut vs=vec![];
 for (i,f) in vars.iter().enumerate(){for r in &vars[..i]{
  let det=f[1]*r[2]-f[2]*r[1];if det==z{continue;}
  let (x,y)=((f[2]*r[0]-f[0]*r[2])/det,(f[0]*r[1]-f[1]*r[0])/det);
  if vars.iter().all(|&v|val(v,x,y)>=z)&&!vs.contains(&(x,y)){vs.push((x,y));}
 }}
 assert!(!vs.is_empty());println!("feasible vertices {vs:?}");
 for (i,&f) in vars.iter().enumerate(){
  let mut vv:Vec<_>=vs.iter().map(|&(x,y)|val(f,x,y)).collect();vv.sort_by(|a,b|a.partial_cmp(b).unwrap());
  println!("{:?} coeff {f:?} range {:?}..{:?}",if i<k{es[i]}else{(i-k,i-k)},vv[0],vv[vv.len()-1]);
 }
}
