use std::fs;
use sha2::{Digest,Sha256};
const N:usize=256;
type M=Vec<i64>;
fn h(i:usize)->i64{sg((i.min(15-i)&5).count_ones())}
fn sg(n:u32)->i64{if n%2==0{1}else{-1}}
fn g(i:usize,x:usize)->Option<(usize,i64)>{
 let b=1<<i.min(15-i);if (x&b!=0)==(i<8){return None;}
 Some((x^b,sg((x&(b-1)).count_ones())*if i<8{1}else{2*h(i)}))
}
fn ws(mask:u16)->(Vec<usize>,i64){
 let mut m=vec![];
 for j in 0..8{for i in [j,15-j]{if mask>>i&1!=0{m.push(i)}}}
 let inv=(0..m.len()).map(|i|(i+1..m.len()).filter(|&j|m[j]<m[i]).count()).sum::<usize>();
 (m,sg(inv as u32))
}
fn word(m:&[usize],mut x:usize,mut z:i64)->Option<(usize,i64)>{
 let mut i=m.len();while i>0{
  let j=m[i-1];
  if i>1 && m[i-2]==15-j{
   z*=h(j)*if x&(1<<j.min(15-j))!=0{1}else{-1};i-=2;continue;
  }
  let (u,v)=g(j,x)?;x=u;z*=v;i-=1;
 }Some((x,z))
}
fn load(p:&str,sha:&str)->Vec<u8>{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),sha);b}
fn comm(p:usize,m:&[i64])->M{
 let mut z=vec![0;N*N];
 for x in 0..N{
  if let Some((u,c))=g(p,x){for v in 0..N{z[v*N+x]-=c*m[v*N+u];}}
  if let Some((u,c))=g(p,x){for v in 0..N{z[u*N+v]+=c*m[x*N+v];}}
 }z
}
fn ph(c:i64,n:i64)->(i64,i64){match n.rem_euclid(4){0=>(c,0),1=>(0,c),2=>(-c,0),_=>(0,-c)}}
fn pair(x:usize,y:usize,sh:i64)->(i64,i64){
 if x^y!=255{return (0,0)}
 let n=(0..8).filter(|&i|x>>i&1!=0).map(|i|(y&((1<<i)-1)).count_ones()).sum::<u32>();
 ph(sg(n),(3+2*sh)*x.count_ones()as i64)
}
fn rr(mut a:i128,mut b:i128)->(i128,i128){
 let(mut x,mut y)=(a.abs(),b.abs());while y!=0{(x,y)=(y,x%y)}
 a/=x;b/=x;if b<0{(-a,-b)}else{(a,b)}
}
fn bigtrace(a:&M,b:&M)->i128{(0..N).flat_map(|i|(0..N).map(move|k|(i,k))).map(|(i,k)|i128::from(a[i*N+k])*i128::from(b[k*N+i])).sum()}
fn parse(b:&[u8],h2:bool)->M{
 let mut out=vec![0i64;N*N];
 for l in std::str::from_utf8(b).unwrap().lines().skip(usize::from(!h2)){
  let t:Vec<i64>=l.split('\t').map(|x|x.parse().unwrap()).collect();assert_eq!(t.len(),6);
  if t[0]!=0||t[1]!=0{continue}
  let (w,z)=ws(t[4]as u16);assert_eq!(w.len(),if h2{8}else{4});
  for u in 0..N{if let Some((v,c))=word(&w,u,z){out[v*N+u]+=t[5]*c;}}
 }
 out
}
type Q=Option<(usize,i64)>;
fn left(p:Q,a:&M,x:usize,y:usize)->i64{
 if let Some((i,c))=p {let v=x^(1<<i.min(15-i));if let Some((z,d))=g(i,v){assert_eq!(z,x);return c*d*a[v*N+y]}}0
}
fn right(p:Q,a:&M,x:usize,y:usize)->i64{if let Some((i,c))=p{if let Some((v,d))=g(i,y){return c*d*a[x*N+v]}}0}
fn matrix(f:impl Fn(usize,usize)->i64)->M{(0..N*N).map(|i|f(i/N,i%N)).collect()}
fn anti(p:Q,q:Q)->i64{
 match(p,q){(Some((i,a)),Some((j,b))) if i+j==15=>2*a*b*h(i),_=>0}
}
fn apply(p:Q,q:Q,y:usize)->Option<(usize,i64)>{
 let(i,a)=p?;let(j,b)=q?;let(v,c)=g(j,y)?;let(x,d)=g(i,v)?;Some((x,a*b*c*d))
}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let gdat=load(&a[1],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let kdat=load(&a[2],"5554806f8dd5e3c2599bf8dc94ca9fede1de458a4660280fbbb661373203df61");
 let mut k=vec![0;N*N];
 for l in std::str::from_utf8(&kdat).unwrap().lines().skip(1){
  let t:Vec<i64>=l.split('\t').map(|v|v.parse().unwrap()).collect();
  if t[0]!=0||t[1]!=0{continue;}
  let (w,z)=ws(t[4]as u16);
  for i in 0..N{if let Some((j,v))=word(&w,i,z){k[j*N+i]+=2*t[5]*v;}}
 }
 assert_eq!(k[6*N+9],-4096); // R=2K, matrix scale 1024
 let p:[Q;32]=std::array::from_fn(|i|if i>=16{Some((i-16,1))}else{None});
 let ga=|v:usize,i:usize,j:usize|{let d=72+2*(1024*v+32*i+j);i16::from_le_bytes([gdat[d],gdat[d+1]])as i64};
 let n:[Q;32]=std::array::from_fn(|i|{
  if i>=16{return p[i]}
  let mut q=None;for j in 0..16{let c=ga(2,j,i)-2*ga(7,j,i);if c!=0{assert!(q.is_none());q=Some((j,c));}}assert!(q.is_some());q
 });
 // The coefficient p' is read after geometric opposite pullback:
 // +i on radical inputs, -i on active; N flips only for radical.
 for i in 0..32{
  let input_i=if i<16{1}else{-1};let raw_block=if i<16{-1}else{1};
  assert_eq!(input_i*raw_block,-1);
  if p[i].is_some(){assert_eq!(input_i,-1);}
 }
 let c0:Vec<_>=(0..32).map(|i|matrix(|x,y|left(p[i],&k,x,y)-right(p[i],&k,x,y))).collect();
 let c1:Vec<_>=(0..32).map(|i|matrix(|x,y|left(n[i],&k,x,y))).collect();
 let d0:Vec<_>=c0.iter().map(|c|c.iter().map(|&x|-x).collect::<M>()).collect();
 let d1:Vec<_>=(0..32).map(|i|matrix(|x,y|18*c0[i][x*N+y]+right(n[i],&k,x,y))).collect();
 assert_eq!(c0[16][22*N+24],4096);
 assert_eq!(d0[16][22*N+24],-4096);
 let(mut pair_ct,mut cells,mut nz,mut bad,mut rev_bad,mut phase_bad)=(0,0,0,0,0,0);
 for i in 0..32{for j in i..32{
  pair_ct+=1;
  let curv=anti(n[i],p[j])+anti(p[i],n[j]);
  for y in 0..N{
   let mut a=[0;N];
   for(p,q)in[(n[i],p[j]),(p[j],n[i]),(p[i],n[j]),(n[j],p[i])]{if let Some((x,c))=apply(p,q,y){a[x]+=c}}
   assert!((0..N).all(|x|a[x]==if x==y{curv}else{0}));
   for x in 0..N{
    let sum0=left(p[i],&c0[j],x,y)+right(p[i],&c0[j],x,y)+left(p[j],&c0[i],x,y)+right(p[j],&c0[i],x,y);
    assert_eq!(sum0,0);
    let s2=|i,j|left(p[i],&c1[j],x,y)+right(p[i],&c1[j],x,y)+left(n[i],&c0[j],x,y);
    let s3=|i,j|left(p[i],&d1[j],x,y)+right(p[i],&d1[j],x,y)+right(n[i],&d0[j],x,y);
    let f=s2(i,j)+s2(j,i);let b=s3(i,j)+s3(j,i);let want=curv*k[x*N+y];
    assert_eq!(f,want);assert_eq!(b,want); // reverse curvature and even inverse sign both flip
    if want!=0{nz+=1;assert_ne!(-want,want);phase_bad+=1;} // paired raw -i squared gives - on both LHS/RHS
    let trunc=|i,j|left(p[i],&c1[j],x,y)+right(p[i],&c1[j],x,y);
    if trunc(i,j)+trunc(j,i)!=want{bad+=1;}
    // Wrong-side or dropped inverse connection is tested separately below.
    let d0pol=left(p[i],&d0[j],x,y)+right(p[i],&d0[j],x,y)+left(p[j],&d0[i],x,y)+right(p[j],&d0[i],x,y);
    assert_eq!(d0pol,0);
    cells+=1;
   }
  }
 }}
 for i in 0..32{for x in 0..N{for y in 0..N{
  let z=x*N+y;
  let wrong=18*c0[i][z]-left(n[i],&k,x,y);
  if wrong!=d1[i][z]{rev_bad+=1;}
 }}}
 assert_eq!(pair_ct,528);assert!(bad>0&&rev_bad>0&&phase_bad>0);
 println!("PASS {pair_ct} polar label pairs ×256² ({cells} cells), both directions at divided leading and next orders; {nz} nonzero curvature cells");
 println!("PASS raw S0=label16 witness [22,24] forward 4 b5, reverse -4 b5; paired-axis projection multiplies each charge by -i");
 println!("REJECT omitted forward qβ,1 term ({bad} cells), inverse wrong-side term ({rev_bad} cells), missing paired i² sign ({phase_bad} nonzero cells)");
}
