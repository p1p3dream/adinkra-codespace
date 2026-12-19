const H:[i64;16]=[1,-1,1,-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1,1];
fn residue(n:i64)->i64{n.rem_euclid(65521)}
fn parity(n:u32)->i64{1-2*i64::from(n.count_ones()&1)}
fn below(n:u32,i:u32)->i64{parity(n%(1<<i))}
pub fn fold(n:u32)->u32{u32::from(((n>>8) as u8).reverse_bits())^(n%256)}
fn gamma(i:u32,w:u32)->i64{
 let b=i.min(15-i);let sign=below(w,b);
 match (i<8,w&(1<<b)!=0){(true,true)=>2*parity(b&5)*sign,(false,false)=>sign,_=>0}
}
pub fn chart(t:u32,p:u32)->Vec<i64>{
 assert!(t<256&&p<2);let mut l=vec![0;65536];let mut v=vec![0;65536];l[0]=1;v[0]=1;
 for m in 1u32..=65535{
  // A fixed least-set-bit elimination of the two archived annihilation recurrences.
  let i=m.trailing_zeros();let a=15-i;let n=m&!(1<<i);let x=(n>>(a))&1;
  let w=t^fold(m);let e=parity(w^p);let h=H[i as usize];let ha=H[a as usize];let b=1<<i.min(a);
  let other=(n&!(1<<a)) as usize;
  let ll=-e*41224*gamma(i,w)*l[n as usize]-i64::from(x)*h*below(n,a)*l[other];
  let rr=e*41224*gamma(a,w^b)*v[n as usize]-i64::from(x)*below(n,a)*v[other];
  l[m as usize]=residue(below(n,i)*ll);v[m as usize]=residue(ha*below(n,i)*rr);
 }
 let norm=residue(l.iter().zip(&v).map(|(a,b)|a*b).sum());
 let n=super::pow(i128::from(norm),65519) as i64;assert_ne!(n,0);
 l.iter_mut().for_each(|a|*a=residue(*a*n));l
}
pub fn coefficient(j:u32,u:u32,w:u32,m:u32,d:&[i64])->i64{
 let i=15-j;let e=parity(u^w);let mut x=-41224*gamma(i,w)*d[m as usize];
 if m&(1<<i)==0{x+=e*below(m,i)*d[(m|(1<<i))as usize];}
 if m&(1<<j)!=0{x+=e*H[i as usize]*below(m,j)*d[(m&!(1<<j))as usize];}
 residue(H[j as usize]*49141*x)
}
