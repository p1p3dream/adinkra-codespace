fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();b=b.abs();while b!=0 {(a,b)=(b,a%b)}a}
#[derive(Clone,Copy,PartialEq,Eq,Debug)] struct F(i128,i128);
impl F{
 fn new(a:i128,b:i128)->Self{assert_ne!(b,0);let g=gcd(a,b)*b.signum();Self(a/g,b/g)}
 fn i(a:i128)->Self{Self(a,1)}
 fn add(self,b:Self)->Self{let g=gcd(self.1,b.1);Self::new(self.0*(b.1/g)+b.0*(self.1/g),self.1/g*b.1)}
 fn neg(self)->Self{Self(-self.0,self.1)}
 fn sub(self,b:Self)->Self{self.add(b.neg())}
 fn mul(self,b:Self)->Self{let x=Self::new(self.0,b.1);let y=Self::new(b.0,self.1);Self::new(x.0*y.0,x.1*y.1)}
 fn div(self,b:Self)->Self{self.mul(Self::new(b.1,b.0))}
}
type Poly=[F;5];
fn p(a:[i128;5])->Poly{a.map(F::i)}
fn product(a:Poly,b:Poly)->Poly{std::array::from_fn(|i|(0..=i).fold(F::i(0),|s,j|s.add(a[j].mul(b[i-j]))))}
fn pow(a:Poly,n:usize)->Poly{(0..n).fold(p([1,0,0,0,0]),|s,_|product(s,a))}
fn bin(a:F,i:usize)->F{(0..i).fold(F::i(1),|x,j|x.mul(a.sub(F::i(j as i128))).div(F::i(j as i128+1)))}
fn main(){
 let c=[F::i(1),F::new(-1,4),F::new(3,16),F::new(-5,32),F::new(35,256)];
 let t=std::array::from_fn(|j|F::new((-1i128).pow(j as u32),2*j as i128+1));
 let f=product(p([1,-4,10,-20,35]),pow(c,4));assert_eq!(f,[F::i(1),F::i(-5),F::new(121,8),F::new(-143,4),F::new(18591,256)]);
 let mut native=[F::i(0);5];
 let b=|n:usize,i:usize|bin(F::i(n as i128),i).0;
 for i in 0..=6{for j in 0..=2{for n in 0..5{
  let a=F::new(-4-(i+j)as i128,2);native[n]=native[n].add(bin(a,n+2).mul(F::new(b(6,i)*b(2,j)*(-1i128).pow(j as u32),16)));
 }}}
 assert_eq!(native,f);assert_ne!(native,product(p([1,-2,3,-4,5]),pow(c,4)));
 for h in 0..=8{let phi=product(f,pow(t,h));assert_eq!(phi[1],F::new(-15-h as i128,3));println!("h={h} phi={phi:?}");}
 let mut slots=[0;5];let mut hmask=[0usize;5];
 for n in 0..=4i32{for k in 0..=6-n{let (d,u)=(6+k-n,6-k-n);for ld in 0..=4{let (sd,su)=(d-ld,u-4+ld);if sd<0||su<0{continue;}for rd in 0..=sd{for ru in 0..=su{if sd+su-rd-ru>4{continue;}slots[n as usize]+=1;hmask[n as usize]|=1<<(rd+ru);}}}}}
 println!("nominal conservative slots by n={slots:?}, right-length bitsets={hmask:?}");
 println!("PASS sinh/cosh prefactor agrees termwise with independent 7×3 binomial expansion; dropped (1+u)^-2 rejected");
}
