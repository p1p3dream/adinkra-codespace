// Identity check over the free associative algebra with central delta and c.
// Laurent coefficients are used ONLY to compare cleared symbolic identities.
// The divisibilities in the actual regular Hom spaces are separate source hypotheses.
use std::collections::BTreeMap;
#[derive(Clone,Debug,PartialEq,Eq,Default)]
struct P(BTreeMap<(i32,i32,Vec<u8>),i64>);
impl P {
  fn m(d:i32,c:i32,w:&[u8],v:i64)->Self{Self(BTreeMap::from([((d,c,w.to_vec()),v)]))}
  fn z()->Self{Self::default()} fn id()->Self{Self::m(0,0,b"",1)}
  fn atom(s:u8)->Self{Self::m(0,0,&[s],1)}
  fn add(&self,b:&Self)->Self{let mut p=self.clone();for(k,v)in &b.0{*p.0.entry(k.clone()).or_default()+=*v;}p.0.retain(|_,v|*v!=0);p}
  fn neg(&self)->Self{Self(self.0.iter().map(|(k,v)|(k.clone(),-v)).collect())}
  fn sub(&self,b:&Self)->Self{self.add(&b.neg())}
  fn mul(&self,b:&Self)->Self{let mut p=Self::z();for((d,c,w),v)in &self.0 {for((e,g,u),s)in &b.0{let mut t=w.clone();t.extend_from_slice(u);*p.0.entry((d+e,c+g,t)).or_default()+=v*s;}}p.0.retain(|_,v|*v!=0);p}
  fn shift(&self,n:i32)->Self{Self(self.0.iter().map(|((d,c,w),v)|((d+n,*c,w.clone()),*v)).collect())}
}
type M=[[P;2];2];
fn mul(a:&M,b:&M)->M{std::array::from_fn(|i|std::array::from_fn(|j|a[i][0].mul(&b[0][j]).add(&a[i][1].mul(&b[1][j]))))}
fn add(a:&M,b:&M)->M{std::array::from_fn(|i|std::array::from_fn(|j|a[i][j].add(&b[i][j])))}
fn sub(a:&M,b:&M)->M{std::array::from_fn(|i|std::array::from_fn(|j|a[i][j].sub(&b[i][j])))}
fn q(x:&P)->M{[[x.clone(),P::m(0,1,b"",1).sub(&x.mul(x)).shift(-1)],[P::id().shift(1),x.neg()]]}
fn edge(x:&P,m:&P,y:&P)->M{[[m.clone(),x.mul(m).sub(&m.mul(y)).shift(-1)],[P::z(),m.clone()]]}
fn h(z:&P)->M{[[P::z(),z.clone()],[P::z(),P::z()]]}
fn main(){
 let x=P::atom(b'x');let y=P::atom(b'y');let z=P::atom(b'z');let v=P::atom(b'v');let u=P::atom(b'u');
 let n=v.add(&z.shift(1));let qq=q(&x);let qp=q(&y);let e=edge(&x,&n,&y);
 assert_eq!(mul(&qq,&e),mul(&e,&qp));
 let hh=h(&z);
 let diff=sub(&e,&edge(&x,&v,&y));
 assert_eq!(diff,add(&mul(&qq,&hh),&mul(&hh,&qp)));
 assert_ne!(diff,sub(&mul(&qq,&hh),&mul(&hh,&qp)));
 let w=P::atom(b'w');let ww=P::atom(b't');let a=P::atom(b'a');let b=P::atom(b'b');
 assert_eq!(mul(&edge(&x,&v,&y),&edge(&y,&u,&w)),edge(&x,&v.mul(&u),&w));
 assert_eq!(mul(&edge(&x,&v,&y),&hh),h(&v.mul(&z)));
 assert_eq!(mul(&hh,&edge(&x,&v,&y)),h(&z.mul(&v)));
 assert_eq!(mul(&h(&v),&h(&u)),h(&P::z()));
 // Coherence of the triple defect under either quadruple reassociation.
 let ij=v;let jk=u;let kl=z;let ik=w;let jl=ww;let il=a;
 let t=|p:&P,r:&P,s:&P|p.mul(r).sub(s).shift(-1);
 assert_eq!(ij.mul(&t(&jk,&kl,&jl)).add(&t(&ij,&jl,&il)),t(&ij,&jk,&ik).mul(&kl).add(&t(&ik,&kl,&il)));
 // The derivative of a transition is not determined by its marked special fibre.
 let rho=P::id().add(&P::id().shift(1));
 let mb=rho.mul(&b);
 assert_eq!(edge(&x,&mb,&y)[0][1],rho.mul(&edge(&x,&b,&y)[0][1]));
 let strict=rho.mul(&rho).sub(&P::id());
 assert_eq!(strict.shift(-1),P::m(0,0,b"",2).add(&P::id().shift(1)));
 assert_ne!(strict,P::z());
 println!("PASS: free noncommuting coefficient identities: transported pencil, divided cyclic defect homotopy, wrong sign rejected, edge composition, horizontal homotopy composition and quadruple reassociation.");
 println!("Negative literal control: rescaling both signed beta embeddings by 1+delta preserves the fibre and d=delta I, but a strict isometry has defect (2delta+delta^2)B after rescaling. No compression coefficient assigned.");
}
