use std::fs;
type V=[i128;9];
const Q:V=[1,-2,2,-2,2,-2,2,-2,2];
const PRIME:i128=65521;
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
type I=[usize;4];
fn df(n:usize)->i128{(0..n).map(|i|2*i as i128+1).product()}
fn fact(n:usize)->i128{(1..=n as i128).product()}
fn pow(x:i128,n:usize)->i128{x.pow(n as u32)}
fn add(a:&mut F,b:F){*a=a.add(b);}
fn basis()->Vec<I>{let mut a=vec![];for d in 0..=5{for x in 0..=d{for y in 0..=d-x{for z in 0..=d-x-y{a.push([x,y,z,d-x-y-z]);}}}}a}
fn moment(e:I)->F{let d=e.iter().sum::<usize>();F::new(-32*df(5-d)*pow(2,d)*e.into_iter().map(fact).product::<i128>(),9*11*13*15*17)}
fn mul_poly(a:&[F],c:F)->Vec<F>{let mut b=vec![F::i(0);a.len()+1];for(i,&x)in a.iter().enumerate(){add(&mut b[i],x.mul(c));add(&mut b[i+1],x);}b}
fn bin_poly(k:usize)->Vec<F>{let mut a=vec![F::i(1)];for i in 0..k{a=mul_poly(&a,F::i(-(i as i128)));}a.into_iter().map(|x|x.div(F::i(fact(k)))).collect()}
fn eval_newton(j:I,i:I)->i128{(0..4).map(|k|if j[k]<i[k]{0}else{fact(j[k])/fact(i[k])/fact(j[k]-i[k])}).product()}
fn moment_newton(i:I)->F{let p=i.map(bin_poly);let mut sum=F::i(0);for a in 0..=i[0]{for b in 0..=i[1]{for c in 0..=i[2]{for d in 0..=i[3]{add(&mut sum,moment([a,b,c,d]).mul(p[0][a]).mul(p[1][b]).mul(p[2][c]).mul(p[3][d]));}}}}sum}
fn angular(t:i128)->F{let mut a=vec![F::i(1)];let mut d=1;for u in 1..=7{if u!=t{a=mul_poly(&a,F::i(-u));d*=t-u;}}a[3].mul(F::new(t.pow(3),d))}
fn invpow(t:i128,j:i32)->F{if j>=0{F::i(t.pow(j as u32))}else{F::new(1,t.pow((-j)as u32))}}
fn ray(z:I,t:i128)->([F;9],F){let mut v=[F::i(0);9];v[0]=F::i(1);for i in 0..4{if z[i]==0{continue;}let x=F::i(if i==1{t}else{1});let y=F::i(z[i] as i128).div(x);v[2*i+1]=x.div(F::i(2)).sub(y.div(F::i(4)));v[2*i+2]=x.div(F::i(2)).add(y.div(F::i(4)));}let q=(0..9).fold(F::i(0),|s,i|s.add(v[i].mul(v[i]).mul(F::i(Q[i]))));assert_eq!(q,F::i(1+z.iter().sum::<usize>() as i128));(v,q)}
fn main(){
 let s=basis();let mut w=vec![F::i(0);126];assert_eq!(s.len(),126);
 for k in (0..126).rev(){w[k]=moment_newton(s[k]);for l in k+1..126{let e=eval_newton(s[l],s[k]);let c=w[l].mul(F::i(e));w[k]=w[k].sub(c);}}
 let mut vals=vec![];for (&z,&a) in s.iter().zip(&w){for t in 1..=if z[1..].contains(&0){1}else{7}{let (v,q)=ray(z,t);let b=if z[1..].contains(&0){a}else{a.mul(angular(t))};vals.push((z,t,v,q,b));}}
 assert_eq!(vals.len(),216);assert_eq!(vals[0].2.map(|x|x.0),[1,0,0,0,0,0,0,0,0]);assert!(vals.iter().all(|x|x.4.0!=0));
 let mut count=0;
 for j in -3i32..=3 {for e in &s {if 2*e.iter().sum::<usize>()+3*j.unsigned_abs() as usize>10{continue;}let mut out=F::i(0);let mut mut_out=F::i(0);for &(z,t,_,_,a) in &vals{
  if j!=0 && z[1..].contains(&0){continue;}let base=(0..4).map(|i|pow(z[i] as i128,e[i])).product::<i128>();let mag=if j>=0{1}else{pow(z[1..].iter().product::<usize>() as i128,(-j)as usize)};
  let p=F::i(base*mag).mul(invpow(t,j));add(&mut out,a.mul(p));if t!=7{add(&mut mut_out,a.mul(p));}
 }assert_eq!(out,if j==0{moment(*e)}else{F::i(0)});if j==1&&*e==[0;4]{assert_ne!(out,mut_out);eprintln!("omission control charged U={}/{}",mut_out.0,mut_out.1);}
 count+=1;}}assert_eq!(count,228);
 let path=std::env::args().nth(1).unwrap();let mut z=String::new();
 for (id,(_,_,v,q,w))in vals.into_iter().enumerate(){
  let s:i128=v.iter().map(|x|x.1).fold(1,|a,b|a/gcd(a,b)*b);
  let scaled_w=w.div(F::i(s.pow(10)));
  z.push_str(&format!("{}\t{}\t{}\t{}\t{}\n",v.map(|x|(x.0*(s/x.1)).to_string()).join("\t"),scaled_w.0,scaled_w.1,id,q.0*s*s));
 }
 fs::write(path,z).unwrap();
 eprintln!("PASS 216 integral rays, 228 exact torus monomials, first e0, all q positive; columns axis[9] weight_num weight_den id q");
}
