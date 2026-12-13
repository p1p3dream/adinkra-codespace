use std::array::from_fn;
#[derive(Copy,Clone,Debug,PartialEq,Eq)]
struct Q(i128,i128);
fn gcd(mut a:i128,mut b:i128)->i128 {while b!=0{(a,b)=(b,a%b);}a.abs()}
fn q(a:i128,b:i128)->Q {assert_ne!(b,0);let c=gcd(a,b)*b.signum();Q(a/c,b/c)}
use std::ops::{Add,Sub,Mul,Neg};
impl Add for Q{type Output=Self;fn add(self,v:Self)->Self{q(self.0*v.1+v.0*self.1,self.1*v.1)}}
impl Mul for Q{type Output=Self;fn mul(self,v:Self)->Self{q(self.0*v.0,self.1*v.1)}}
impl Neg for Q{type Output=Self;fn neg(self)->Self{Q(-self.0,self.1)}}
impl Sub for Q{type Output=Self;fn sub(self,v:Self)->Self{self+-v}}
const Z:Q=Q(0,1);const I:Q=Q(1,1);
type P=[Q;3];type Jet=[P;7];
const O:P=[Z;3];
fn prod(a:P,b:P)->P{from_fn(|d|(0..=d).fold(Z,|s,i|s+a[i]*b[d-i]))}
fn add(a:P,b:P)->P{from_fn(|i|a[i]+b[i])}
fn neg(a:P)->P{a.map(|x|-x)}
fn convolve(a:Jet,b:Jet)->Jet{from_fn(|d|(0..=d).fold(O,|s,i|add(s,prod(a[i],b[d-i]))))}
fn imm(v:Q)->P{[v,Z,Z]}
fn inverse(a:Jet)->Jet{
 assert_eq!(a[0],imm(I));
 let mut b=[O;7];b[0]=imm(I);
 for n in 1..=6 {b[n]=neg((1..=n).fold(O,|s,j|add(s,prod(a[j],b[n-j]))));}
 let mut check=[O;7];check[0]=imm(I);assert_eq!(convolve(a,b),check);assert_eq!(convolve(b,a),check);b
}
fn edge(a_plus:Jet,a_minus:Jet,s:Jet)->Jet {
 let w=convolve(inverse(a_plus),s);
 from_fn(|i|add(a_minus[i],neg(w[i])))
}
fn main(){
 let mut state=0x50000117u64;let mut r=||{state=state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);q(((state>>47)%39)as i128-19,((state>>59)%7+1)as i128)};
 for _ in 0..256 {
  let [a3,a5,a6,btp,btm,bsp,bsm,g3,g4,g5,g6]=from_fn(|_|r());
  let a=[I,q(9,1),q(93,2),a3,q(674,1),a5,a6];
  let mut m=a.map(imm);let mut n=m;
  m[3][1]=q(1,7);n[3][1]=q(1,7);m[4][1]=q(9,7);n[4][1]=q(9,7);
  m[5][1]=btp;n[5][1]=btm;m[6][1]=bsp;n[6][1]=bsm;
  let g=[I,q(18,1),q(174,1),g3,g4,g5,g6].map(imm);
  let v=edge(m,n,g);
  let aa=convolve(a.map(imm),a.map(imm));let d:Vec<_>=(0..=6).map(|i|aa[i][0]-g[i][0]).collect();
  let t=g3-q(2,1)*a3-q(837,1);
  assert_eq!(v[6],[d[6]-q(9,1)*d[5]+q(69,2)*d[4]+(q(108,1)-a3)*d[3],bsp+bsm+t*q(1,7),q(-1,49)]);
  assert_eq!(v[5],[d[5]-q(9,1)*d[4]+q(69,2)*d[3],btp+btm,Z]);
  let u=q(4,9);
  let mut g6=g;g6[6][0]=g6[6][0]+u;let v6=edge(m,n,g6);
  assert_eq!(v6[6],add(v[6],imm(-u)));assert_eq!(v6[..6],v[..6]);
  let mut g3=g;g3[3][0]=g3[3][0]+u;assert_eq!(edge(m,n,g3)[6][1]-v[6][1],u*q(1,7));
  let mut m1=m;let mut n1=n;m1[6][1]=m1[6][1]+u;n1[6][1]=n1[6][1]+u;
  assert_eq!(edge(m1,n1,g)[6],add(v[6],[Z,q(2,1)*u,Z]));
  let mut m2=m;let mut n2=n;m2[6][0]=m2[6][0]+u;n2[6][0]=n2[6][0]+u;
  assert_eq!(edge(m2,n2,g)[6],add(v[6],imm(q(2,1)*u)));
  let mut s=aa;s[6][0]=s[6][0]-q(1,7);
  let t6=edge(m,n,s)[6];assert_eq!(t6[0]+q(7,1)*t6[2],Z);
 }
 println!("PASS 256 exact independent coefficient-recurrence inverse controls, nonsymmetric fifth/sixth K jets; g6/g3 and paired scalar/K perturbations, trace-zero Gram rule");
}
