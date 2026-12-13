use std::{fs,collections::BTreeMap};
type M=[[i64;32];32];
fn m(f:impl Fn(usize,usize)->i64)->M{std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))}
fn a(x:M,y:M,c:i64)->M{m(|i,j|x[i][j]+c*y[i][j])}
fn scale(x:M,k:i64)->M{m(|i,j|k*x[i][j])}
fn mul(x:M,y:M)->M{m(|i,j|(0..32).map(|k|x[i][k]*y[k][j]).sum())}
fn tr(x:M)->M{m(|i,j|x[j][i])}
fn s(n:u32)->i64{if n%2==0{1}else{-1}}
fn h(i:usize)->i64{s((i&5).count_ones())}
type V=BTreeMap<u16,i64>;
fn put(z:&mut V,k:u16,v:i64){let x=z.get(&k).unwrap_or(&0)+v;if x!=0{z.insert(k,x);}else{z.remove(&k);}}
fn op(v:&V,i:usize,left:bool,sg:i64)->V{
 let mut z=V::new();for (&m,&c) in v{let x=1<<i;let y=1<<(15-i);
 if m&x!=0{put(&mut z,m^x,c*s((m&(x-1)).count_ones()));}
 if m&y==0{put(&mut z,m^y,c*s((m&(y-1)).count_ones())*sg*h(i)*if left{1}else{-1});}
 } z
}
fn emb(b:u8,u:u8,sg:i64)->V{
 let mut o=V::from([(0,1)]);
 for i in 0..8{for (m,c) in o.clone(){put(&mut o,m|(1<<i)|(1<<(15-i)),sg*h(i)*c);}}
 for i in (0..8).rev(){if u>>i&1!=0{o=op(&o,15-i,false,sg);}}
 for i in (0..8).rev(){if b>>i&1!=0{o=op(&o,i,true,sg);}}
 o
}
fn phase(x:i64,k:i32)->(i64,i64){match k.rem_euclid(4){0=>(x,0),1=>(0,x),2=>(-x,0),_=>(0,-x)}}
fn main(){
 let args:Vec<_>=std::env::args().collect();
 let b=fs::read(&args[1]).unwrap();assert_eq!(&b[..8],b"SQPGATE1");
 let j=fs::read_to_string(&args[2]).unwrap();assert!(j.contains("inverse active label -i and radical +i"));
 let gamma=|w:usize|m(|i,j|{let k=72+2*(1024*w+32*i+j);i16::from_le_bytes([b[k],b[k+1]]) as i64});
 let id=m(|i,j|i64::from(i==j));let zeros=scale(id,0);
 let k=scale(gamma(1),2);let l=gamma(6);
 let e=a(gamma(2),gamma(7),-2);
 assert_eq!(a(mul(k,l),mul(l,k),1),scale(id,2));
 let t=m(|i,j|if i==j{if i<16{-1}else{1}}else{0});
 assert_eq!(a(mul(k,l),mul(l,k),-1),scale(t,-2));
 let c=m(|i,j|if j==31-i{s((i&21).count_ones())}else{0});
 // Native g=iT, hence g^T C g = -T^T C T. 
 assert_eq!(scale(mul(tr(t),mul(c,t)),-1),c);
 assert_eq!(mul(t,mul(k,t)),scale(k,-1));assert_eq!(mul(t,mul(l,t)),scale(l,-1));assert_eq!(mul(t,mul(e,t)),e);
 let w=mul(a(k,l,-1),e);assert_eq!(mul(w,w),scale(id,-4));
 let x=mul(e,l);let y=mul(e,k);let a1=a(scale(id,2),x,1);let a1i=a(scale(id,2),x,-1);
 assert_eq!(mul(a1,a1i),scale(id,4));
 assert_eq!(mul(tr(a1),mul(c,a1)),scale(c,4));
 for z in 1..=8i64{
   let d=m(|i,j|if i!=j{0}else if i<16{1}else{z*z});
   let a2=mul(mul(a(scale(id,2*z*z),y,1),d),w); // denominator 4s^3
   let n=a(k,l,z*z-1);let p=a(a(k,e,1),l,z*z);
   assert_eq!(mul(a1,n),mul(p,a1));assert_eq!(mul(a2,n),mul(p,a2));
   assert_eq!(mul(tr(a2),mul(c,a2)),scale(c,16*z.pow(6)));
   let edge=mul(a1i,a2); // denominator 8s^3
   let delta2=1-z*z;
   let x2=m(|i,j|if i<16&&j>=16{-2*e[i][j-16]}else if i>=16&&j<16{delta2*e[i-16][j]}else{0});
   assert_eq!(edge,scale(a(scale(id,2),x2,1),4*z*z));
   let gp=mul(a1,mul(t,a1i)); // physical reversal i*gp/4; adapted to physical p, not constant g.
   assert_eq!(mul(gp,p),scale(mul(p,gp),-1));
   assert_eq!(mul(gp,gp),scale(id,16));
   let negb=mul(gp,mul(a2,t)); // negative section numerator, denominator 4× original.
   assert_eq!(mul(negb,n),mul(p,negb)); // equivalently on -n→-p
   let lower=mul(a1i,negb); assert_eq!(lower,scale(mul(t,mul(edge,t)),4));
   assert_eq!(mul(gp,a2),mul(negb,t));
   if z==2{assert_ne!(mul(t,p),scale(mul(p,t),-1));assert_ne!(scale(edge,4),lower);assert_ne!(scale(lower,-1),lower);}
 }
 assert_ne!(mul(a1,t),zeros);
 let mut cells=0;let mut badvac=0;let mut deck=0;
 for b in 0..=255u8{for u in [0,1,128,191,255]{
 let p=emb(b,u,1);let n=emb(b,u,-1);assert_eq!(p.keys().collect::<Vec<_>>(),n.keys().collect::<Vec<_>>());
 for (mask,v) in p{
  let lhs=phase(v,-(mask.count_ones() as i32));let power=(b.count_ones()+u.count_ones()) as i32;
  assert_eq!(lhs,phase(n[&mask],power));
  badvac+=usize::from(lhs!=phase(v,power));deck+=usize::from(lhs!=phase(n[&mask],-power));cells+=1;
 }
 }}
 assert!(badvac>0&&deck>0);
 for k in 0..=2 {for r in 0..=4 {let pop=r+11-2*k; let radphase=16-pop; let lambda=2*r-4;for b in [0u8,1,127] {for u in [0u8,2,191] {let active=(b.count_ones()+u.count_ones()) as i32;assert_eq!(phase(1,radphase+lambda+active),phase(1,r-15+2*k+active));}}}}
 println!("PASS exact raw 32 coordinate squares at both signs; 8 rational s controls, cleared polynomials in s^2 have degree <=4");
 println!("mutations rejected: constant reversal at physical p, untransported same matrix, one-edge deck");
 println!("PASS {cells} raw Fock coefficients; wrong plus vacuum mutations {badvac}, isolated deck mutations {deck}");
}
