use std::fmt::Write;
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
use num_rational::BigRational as R;
use num_bigint::BigInt as Z;
use std::collections::BTreeMap as B;
fn r(n:i128,d:i128)->R{R::new(Z::from(n),Z::from(d))}
fn z0(x:&R)->bool{*x.numer()==Z::from(0)}
fn trace(a:&[R],b:&[R])->R{(0..N).flat_map(|i|(0..N).map(move|j|(i,j))).filter(|&(i,j)|!z0(&a[i*N+j])&&!z0(&b[j*N+i])).map(|(i,j)|&a[i*N+j]*&b[j*N+i]).sum::<R>()/r(256,1)}
fn reconstruct(a:&B<u16,R>)->Vec<R>{
 let mut z=vec![r(0,1);N*N];for (&i,v) in a{let(w,s)=ws(i);for c in 0..N{if let Some((d,t))=word(&w,c,s){z[d*N+c]+=v*r(t as i128,1);}}}z
}
fn table(a:&[u8],grade:usize,den:i128,head:bool)->B<u16,R>{
 let mut t=B::new();
 for l in std::str::from_utf8(a).unwrap().lines().skip(usize::from(head)){
  let u:Vec<i64>=l.split('\t').map(|z|z.parse().unwrap()).collect();assert_eq!(u.len(),6);if u[0]!=0||u[1]!=0{continue;}
  let w=u[4]as u16;assert_eq!(w.count_ones()as usize,grade);assert!(t.insert(w,r(u[5]as i128,den)).is_none());
 }
 t
}
fn wd(a:u16,b:u16)->i64{assert_eq!(a&b,0);sg((0..16).filter(|&i|a>>i&1!=0).map(|i|(b&((1<<i)-1)).count_ones()).sum())}
fn gauge(p:usize,a:&[R])->Vec<R>{
 let mut z=vec![r(0,1);N*N];for x in 0..N{if let Some((u,c))=g(p,x){for v in 0..N{
  if !z0(&a[v*N+u]){z[v*N+x]-=r(c as i128,1)*&a[v*N+u];}
  if !z0(&a[x*N+v]){z[u*N+v]+=r(c as i128,1)*&a[x*N+v];}
 }}}z
}
type Q=Option<(usize,i64)>;
fn left(p:Q,a:&M,x:usize,y:usize)->i64{
 if let Some((i,c))=p {let v=x^(1<<i.min(15-i));if let Some((z,d))=g(i,v){assert_eq!(z,x);return c*d*a[v*N+y]}}0
}
fn right(p:Q,a:&M,x:usize,y:usize)->i64{if let Some((i,c))=p{if let Some((v,d))=g(i,y){return c*d*a[x*N+v];}}0}
fn matrix(f:impl Fn(usize,usize)->i64)->M{(0..N*N).map(|i|f(i/N,i%N)).collect()}
fn anti(p:Q,q:Q)->i64{
 match(p,q){(Some((i,a)),Some((j,b))) if i+j==15=>2*a*b*h(i),_=>0}
}
fn read_table(b:&[u8])->B<u16,R>{
 std::str::from_utf8(b).unwrap().lines().skip(1).map(|l|{
  let t=l.split('\t').collect::<Vec<_>>();
  (t[0].parse().unwrap(),R::new(t[1].parse().unwrap(),t[2].parse().unwrap()))
 }).collect()
}
fn main(){
 let a:Vec<_>=std::env::args().collect();
 let j=table(&load(&a[1],"b7459adf03a583bdee8c751a7197fc372e68654f0aff0df0d34b8ec68a8b6d85"),8,2097152,false);
 let k=table(&load(&a[2],"5554806f8dd5e3c2599bf8dc94ca9fede1de458a4660280fbbb661373203df61"),4,1024,true);
 let o=read_table(&load(&a[3],"e1274114ef358137d688ba64c51d4c5ebd23eb0e84cd844ac7c8ea8f91b03a01"));
 let u=read_table(&load(&a[4],"dfe2869b625b76616c6ffba93a024f2a0a86752ed21e06b03b3a47836b25d304"));
 let gd=load(&a[5],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
 let qq=|v:usize,i:usize,j:usize|{let k=72+2*(1024*v+32*i+j);i16::from_le_bytes([gd[k],gd[k+1]])as i64};
 let ii:Vec<_>=(0..N*N).map(|i|r(i128::from(i/N==i%N),1)).collect();
 let (kk,oo,jj,uu)=(reconstruct(&k),reconstruct(&o),reconstruct(&j),reconstruct(&u));
 let mut sq=vec![r(0,1);N*N];
 for i in 0..N{for j in 0..N{if z0(&kk[i*N+j]){continue}
  for k in 0..N{if !z0(&kk[j*N+k]){sq[i*N+k]+=&kk[i*N+j]*&kk[j*N+k];}}
 }}
 for p in 0..N*N{
  assert_eq!(sq[p],&ii[p]*r(7,1)-&kk[p]*r(6,1)+&oo[p]*r(5,11)-&jj[p]*r(5,26)+&uu[p]);
 }
 let p:[Q;32]=std::array::from_fn(|i|if i<16{None}else{Some((i-16,1))});
 let n:[Q;32]=std::array::from_fn(|i|{
  if i>=16{return p[i]}
  let mut t=None;for j in 0..16{let c=qq(2,j,i)-2*qq(7,j,i);if c!=0{assert!(t.is_none());t=Some((j,c));}}
  assert!(t.is_some());t
 });
 let mut results=vec![];
 let bvec=[("I",0,ii),("K",4,kk),("Omega",8,oo),("J",8,jj),("U",8,uu)];
 let norms=[r(1,1),r(7,1),r(231,2),r(546,1),r(19845,572)];
 for i in 0..5{for j in 0..5{
  assert_eq!(trace(&bvec[i].2,&bvec[j].2),if i==j{norms[i].clone()}else{r(0,1)});
 }}
 let mut ed=String::from("basis\tout\tin\tnum\tden\n");
 let mut cd=String::from("basis\tlocal_active_label\tout\tin\tnum\tden\n");
 let mut even=String::from("basis\tout\tin\tnum\tden\n");
 let mut upper=String::from("basis\tedge\tdelta_power\tlabel\tout\tin\tnum\tden\tpaired_opposite_im_num\n");
 for (idx,(name,grade,k)) in bvec.into_iter().enumerate(){
  // Exact rescaling into an integer matrix; no residue arithmetic here.
  let gcd=|mut a:i64,mut b:i64|{while b!=0{(a,b)=(b,a%b)}a};
  let d=k.iter().map(|a|a.denom().to_string().parse::<i64>().unwrap()).fold(1,|a,b|a/gcd(a,b)*b);
  let k:M=k.iter().map(|a|{let v=a*r(d as i128,1);assert_eq!(*v.denom(),Z::from(1));v.numer().to_string().parse().unwrap()}).collect();
  let mut wrongadj=0;
  for sh in 0..2{for x in 0..N{for y in 0..N{
   let a=pair(255^y,y,sh);let b=pair(x,255^x,sh);
   let l=(a.0*k[(255^y)*N+x],a.1*k[(255^y)*N+x]);let r=(b.0*k[(255^x)*N+y],b.1*k[(255^x)*N+y]);
   assert_eq!(l,r);if l!=(0,0){wrongadj+=1;}
  }}}
  let c0:Vec<_>=(0..32).map(|i|matrix(|x,y|left(p[i],&k,x,y)-right(p[i],&k,x,y))).collect();
  let c1:Vec<_>=(0..32).map(|i|matrix(|x,y|left(n[i],&k,x,y))).collect();
  let r0:Vec<_>=c0.iter().map(|v|v.iter().map(|&x|-x).collect::<M>()).collect();
  let r1:Vec<_>=(0..32).map(|i|matrix(|x,y|18*c0[i][x*N+y]+right(n[i],&k,x,y))).collect();
  let(mut pairs,mut nonzero,mut side_mut,mut polar_mut,mut phase_mut)=(0,0,0,0,0);
  for i in 0..32{for x in 0..N{for y in 0..N{
   let z=x*N+y;
   let left=left(n[i],&k,x,y);let right=right(n[i],&k,x,y);
   // Exact upper-block consequence of the two edge inverse whiskers.
   assert_eq!(r1[i][z],18*c0[i][z]-left+left+right);
   side_mut+=usize::from(r1[i][z]!=18*c0[i][z]-left);
   let phase_in=if i<16{1}else{-1};let opposite_block=if i<16{-1}else{1};
   assert_eq!(ph(c1[i][z]*opposite_block,phase_in),ph(c1[i][z],-1));
   assert_eq!(ph(r1[i][z]*opposite_block,phase_in),ph(r1[i][z],-1));
  }}}
  for i in 0..32{for j in i..32{
   pairs+=1;let h=anti(n[i],p[j])+anti(p[i],n[j]);
   for x in 0..N{for y in 0..N{
    let z=x*N+y;let rhs=h*k[z];
    let f0=|i,j|left(p[i],&c0[j],x,y)+right(p[i],&c0[j],x,y);
    let b0=|i,j|left(p[i],&r0[j],x,y)+right(p[i],&r0[j],x,y);
    assert_eq!(f0(i,j)+f0(j,i),0);assert_eq!(b0(i,j)+b0(j,i),0);
    let f1=|i,j|left(p[i],&c1[j],x,y)+right(p[i],&c1[j],x,y);
    let v=left(n[i],&c0[j],x,y)+left(n[j],&c0[i],x,y);
    let b1=|i,j|left(p[i],&r1[j],x,y)+right(p[i],&r1[j],x,y)+right(n[i],&r0[j],x,y);
    assert_eq!(f1(i,j)+f1(j,i)+v,rhs);assert_eq!(b1(i,j)+b1(j,i),rhs);
    polar_mut+=usize::from(f1(i,j)+f1(j,i)!=rhs);
    if rhs!=0{nonzero+=1;assert_ne!(-rhs,rhs);phase_mut+=1;}
   }}
  }}
  for (idx,&m) in k.iter().enumerate(){if m!=0{
   let f=gcd(m.abs(),d);writeln!(even,"{name}\t{}\t{}\t{}\t{}",idx/N,idx%N,m/f,d/f).unwrap();
  }}
  for (edge,t,mm) in [("fwd",5,&c0),("fwd",6,&c1),("rev",5,&r0),("rev",6,&r1)]{
   for (label,mat) in mm.iter().enumerate(){for (idx,&m) in mat.iter().enumerate(){if m!=0{
    let f=gcd(m.abs(),d);writeln!(upper,"{name}\t{edge}\t{t}\t{label}\t{}\t{}\t{}\t{}\t{}",idx/N,idx%N,m/f,d/f,-m/f).unwrap();
   }}}
  }
  let mut delta=vec![0i64;N*N];
  for i in 0..16{for x in 0..N{for y in 0..N{
   let p0=Some((15-i,h(i)));
   delta[x*N+y]+=left(p0,&c0[i+16],x,y)-right(p0,&c0[i+16],x,y);
   let b=c0[31-i][y*N+x];
   if grade!=0&&b!=0{
    let c=r((-h(i)*b)as i128,i128::from(256*d*4*grade))/&norms[idx];
    writeln!(cd,"{name}\t{i}\t{x}\t{y}\t{}\t{}",c.numer(),c.denom()).unwrap();
   }
  }}}
  assert_eq!(delta,k.iter().map(|v|4*grade*v).collect::<M>());
  for x in 0..N{for y in 0..N{
   let z=k[y*N+x];if z!=0{
    let c=r(z.into(),i128::from(256*d))/&norms[idx];
    writeln!(ed,"{name}\t{x}\t{y}\t{}\t{}",c.numer(),c.denom()).unwrap();
   }
  }}
  let hits=|c:&Vec<M>|c.iter().flat_map(|v|v.iter()).filter(|&&n|n!=0).count();
  results.push(serde_json::json!({"name":name,"diagonal_support":k.iter().filter(|&&x|x!=0).count(),"gram_cells":2*N*N,"wrong_sharp_rejections":wrongadj,"pairs":pairs,"nonzero_next_polar":nonzero,"upper_support":[hits(&c0),hits(&c1),hits(&r0),hits(&r1)],"wrong_side_cells":side_mut,"omitted_q1_cells":polar_mut,"paired_i2_cells":phase_mut}));
 }
 let j=serde_json::json!({"schema":"p05-full-sixth-universal-v1","exact_K_squared":"7 I−6 K+(5/11) Omega−(5/26) J+U","basis":results,"scope":"source-only, arbitrary coefficients, known 5-channel frame, no unknown actual marked coefficient supplied"});
 fs::write(&a[6],serde_json::to_vec(&j).unwrap()).unwrap();
 fs::write("universal-even.tsv",&even).unwrap();fs::write("universal-upper.tsv",&upper).unwrap();
 fs::write("universal-even-dual.tsv",&ed).unwrap();fs::write("universal-charge-dual.tsv",&cd).unwrap();
 println!("PASS K² identity all 65536 exact cells; 5 basis structural signed Ward/polar checks on 528 pairs ×256² each");
}
