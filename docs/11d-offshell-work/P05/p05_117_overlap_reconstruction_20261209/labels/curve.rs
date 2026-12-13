use std::fs;
type M=[[i64;32];32];
fn mat(f:impl Fn(usize,usize)->i64)->M {std::array::from_fn(|i|std::array::from_fn(|j|f(i,j)))}
fn tr(a:M)->M{mat(|i,j|a[j][i])}
fn mul(a:M,b:M)->M{mat(|i,j|(0..32).map(|k|a[i][k]*b[k][j]).sum())}
fn add(a:M,b:M)->M{mat(|i,j|a[i][j]+b[i][j])}
fn scale(a:M,s:i64)->M{mat(|i,j|s*a[i][j])}
fn cross(a:M,c:M,b:M)->M{mul(tr(a),mul(c,b))}
fn main(){
 let f=fs::read(std::env::args().nth(1).unwrap()).unwrap(); assert_eq!(&f[..8],b"SQPGATE1");
 let gamma=|w|mat(|i,j|{let p=72+2*(1024*w+32*i+j);i16::from_le_bytes([f[p],f[p+1]]) as i64});
 let eye=mat(|i,j|i64::from(i==j));let p=mat(|i,j|i64::from(i==j&&i>=16));
 let sign=|i:usize|if (i&21).count_ones()%2==0 {1}else{-1};
 let k=gamma(1usize);let ell2=gamma(6usize);
 let c0=mat(|i,j|2*sign(i)*k[31-i][j]);let c1=mat(|i,j|-2*sign(i)*ell2[31-i][j]);
 assert_eq!(mul(p,mul(c0,p)),c0); assert_eq!(mul(p,c1),[[0;32];32]);
 let gtilde=add(scale(mul(k,ell2),1),scale(mul(ell2,k),-1));
 assert_eq!(gtilde,mat(|i,j|if i==j{if i<16{1}else{-1}}else{0}));
 // Literal root v*=Gamma_2/2-Gamma_7. In the raw table gamma(2) is already halved.
 let v=add(gamma(2usize),scale(gamma(7usize),-2));
 assert_eq!(mul(v,v),scale(eye,-2));
 let a=mat(|i,j|if i<16&&j<16 {v[i][j]}else{0});
 assert_eq!(v,mat(|i,j|if i<16&&j<16 {a[i][j]}else if i>=16&&j>=16{-a[i-16][j-16]}else{0}));
 let upper=mat(|i,j|if i<16&&j>=16{-a[i][j-16]}else{0});
 let lower=mat(|i,j|if i>=16&&j<16{a[i-16][j]}else{0});
 assert_eq!(mul(mul(gtilde,upper),gtilde),scale(upper,-1));
 assert_eq!(mul(mul(gtilde,lower),gtilde),scale(lower,-1));
 for eps in [1,-1] { for s in 1..=9 {
   let d2=1-s*s; // 2δ
   let x2=scale(add(scale(upper,2),scale(lower,d2)),eps);
   let n=add(scale(eye,2),x2); let ni=add(scale(eye,2),scale(x2,-1)); // 2s U, 2s U^-1
   let metric=scale(add(scale(c0,2),scale(c1,d2)),eps); // 2 Clifford scalar
   let r=scale(c1,eps);let act=scale(c0,eps);
   let t=mul(p,n);let l=add(scale(p,4),scale(lower,2*eps*(s+1))); // 2s(s+1) L
   let li=add(scale(p,4),scale(lower,-2*eps*(s+1)));
   assert_eq!(mul(n,ni),scale(eye,4*s*s));assert_eq!(mul(ni,n),scale(eye,4*s*s));
   assert_eq!(cross(n,metric,n),scale(metric,4*s*s));
   if s==2 {let wrong=scale(add(scale(c0,2),scale(c1,-d2)),eps); assert_ne!(cross(n,wrong,n),scale(wrong,4*s*s));}
   assert_eq!(scale(add(t,scale(p,-2*s)),2*(s+1)),scale(l,d2));
   assert_eq!(add(mul(l,ni),scale(li,2*s)),[[0;32];32]);
   let diff=scale(add(scale(cross(n,r,n),-1),scale(r,4*s*s)),s+1);
   assert_eq!(diff,add(cross(t,act,l),cross(l,act,scale(p,2*s))));
 }}
 let terms:Vec<_>=(0..16).flat_map(|i|(0..16).filter_map(move|j|(a[i][j]!=0).then_some((i,j,a[i][j])))).collect();
 assert_eq!(terms.len(),16);
 println!("A(row,col,value)={terms:?}");
 println!("PASS: both signs, 9 distinct rational controls each, polynomial numerator degree <= 6; U/inverse, metric, regular L, inverse L, pair homotopy");
}
