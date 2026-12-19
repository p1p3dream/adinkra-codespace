use std::{collections::BTreeMap as Map,fs};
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
fn val(v:V,e:V)->i128{(0..9).map(|i|v[i].pow(e[i]as u32)).product()}
fn moment(e:V)->F{
 if e.iter().any(|x|x%2!=0){return F::i(0)}
 let p:i128=e.iter().sum();assert_eq!(p,8);
 let(mut a,mut b)=(16,9*11*13*15);
 for i in 0..9{for j in 0..e[i]/2{a*=2*j+1;b*=Q[i]}}
 F::new(a,b)
}
fn combos(i:usize,k:usize,c:&mut Vec<usize>,out:&mut Vec<Vec<usize>>){
 if k==0{out.push(c.clone());return}
 for j in i..=9-k{c.push(j);combos(j+1,k-1,c,out);c.pop();}
}
fn monoms(s:&[usize],n:i128,e:V,out:&mut Vec<V>){
 if s.is_empty(){if n==0{out.push(e);}return}
 let i=s[0];for k in (2..=n).step_by(2){let mut u=e;u[i]=k;monoms(&s[1..],n-k,u,out);}
}
fn design(s:&[usize])->Vec<V>{
 let mut base=[0;9];for &i in s{base[i]=1;}
 match s.len(){
  1|4=>vec![base],
  2=>(2..=4).map(|q|{let mut a=base;a[s[1]]=q;a}).collect(),
  3=>s.iter().map(|&i|{let mut a=base;a[i]=2;a}).collect(),
  _=>unreachable!()
 }
}
fn fit(a:&mut [Vec<F>])->Vec<F>{
 let n=a.len();for i in 0..n{
  let j=(i..n).find(|&j|a[j][i].0!=0).unwrap();a.swap(i,j);
  let p=a[i][i];for x in &mut a[i][i..]{*x=x.div(p)}
  let y=a[i].clone();
  for (j,row) in a.iter_mut().enumerate(){if i!=j{
   let x=row[i];for k in i..=n{row[k]=row[k].sub(x.mul(y[k]));}
  }}
 }
 a.iter().map(|r|r[n]).collect()
}
fn main(){
 let mut groups=Map::<Vec<usize>,Vec<(V,F)>>::new();let mut es=vec![];
 for j in (1..=4).rev(){
  let mut sets=vec![];combos(0,j,&mut vec![],&mut sets);
  for s in sets{
   let nodes=design(&s);let mut ee=vec![];monoms(&s,8,[0;9],&mut ee);assert_eq!(ee.len(),nodes.len());
   let mut lin=vec![];
   for &e in &ee{
    let mut target=moment(e);
    for (t,cont) in &groups{
     if t.len()<=s.len()||!s.iter().all(|i|t.contains(i)){continue}
     for &(v,w) in cont{target=target.sub(w.mul(F::i(val(v,e))));}
    }
    let mut row:Vec<_>=nodes.iter().map(|&v|F::i(val(v,e))).collect();row.push(target);lin.push(row);
   }
   es.extend(ee);
   groups.insert(s,nodes.into_iter().zip(fit(&mut lin)).collect());
  }
 }
 assert_eq!(es.len(),495);
 // Independently check exact moment at every even exponent pattern.
 for e in es{
  let mut a=F::i(0);
  for (s,gg) in &groups{
   if !(0..9).all(|i|e[i]==0||s.contains(&i)){continue}
   for &(v,w) in gg{a=a.add(w.mul(F::i(val(v,e))));}
  }
  assert_eq!(a,moment(e));
 }
 let mut nodes=vec![];
 for j in 1..=4{
  for (s,gg) in &groups{
   if s.len()!=j{continue}
   for &(v,w) in gg{for bits in 0..1<<(j-1){
    let mut z=v;
    for k in 1..j{if bits&(1<<(k-1))!=0{z[s[k]]=-z[s[k]];}}
    nodes.push((z,w.div(F::i(1<<(j-1)))));
   }}
  }
 }
 assert_eq!(nodes.len(),2241);assert_eq!(nodes[0].0,[1,0,0,0,0,0,0,0,0]);
 let tmp:Map<_,_>=nodes.iter().copied().collect();assert_eq!(tmp.len(),nodes.len());
 let eval=|ff:fn(V)->i128|nodes.iter().fold(F::i(0),|s,&(v,w)|s.add(w.mul(F::i(ff(v)))));
 assert_eq!(eval(|v|(0..9).map(|i|Q[i]*v[i]*v[i]).sum::<i128>().pow(4)),F::i(16));
 assert_eq!(eval(|v|v[0].pow(3)*v[1].pow(3)*v[2].pow(2)+v[0]*v[1]*v[2].pow(3)*v[3].pow(3)),F::i(0));
 let corner=eval(|v|v[0].pow(6)*v[1].pow(2));assert_eq!(corner,F::new(-120,9*11*13*15));
 let lost_sign=nodes.iter().fold(F::i(0),|s,&(v,w)|s.add(w.mul(F::i(v[0].abs().pow(3)*v[1].abs().pow(3)*v[2].pow(2)))));
 assert_ne!(lost_sign,F::i(0));
 let omitted_high=nodes.iter().filter(|(v,_)|v.iter().filter(|&&c|c!=0).count()<4).fold(F::i(0),|s,&(v,w)|s.add(w.mul(F::i(v[..4].iter().map(|c|c*c).product()))));
 assert_eq!(omitted_high,F::i(0));assert_ne!(eval(|v|v[..4].iter().map(|c|c*c).product()),F::i(0));
 let a:Vec<_>=std::env::args().collect();
 if a.get(1).map(String::as_str)==Some("--grid"){
  for (v,F(n,d)) in nodes{println!("{}\t{n}\t{d}",v.map(|n|n.to_string()).join("\t"));}return;
 }
 let z=tmp.keys().filter(|v|(0..9).map(|i|Q[i]*v[i]*v[i]).sum::<i128>()==0).count();
 println!("PASS 2241 distinct nodes ({} null), 495 exact even degree-eight moments; sign-orbit odd cancellation and radial q^4=16",z);
 if a.len()>1{
  let mut seen=Map::new();
  for l in fs::read_to_string(&a[1]).unwrap().lines(){
   let x:Vec<i128>=l.split('\t').map(|v|v.parse().unwrap()).collect();assert_eq!(x.len(),10);
   let v:V=x[..9].try_into().unwrap();assert!(tmp.contains_key(&v));assert!((0..PRIME).contains(&x[9]));assert!(seen.insert(v,x[9]).is_none());
  }
  assert_eq!(seen.len(),2241);
  let r=|a:i128|a.rem_euclid(PRIME);
  let inv=|mut x:i128|{assert_ne!(r(x),0);let(mut z,mut e)=(1,PRIME-2);while e!=0{if e&1!=0{z=r(z*x)}x=r(x*x);e>>=1}z};
  let out=nodes.iter().fold(0,|a,&(v,F(n,d))|r(a+r(r(n)*inv(d))*seen[&v]));
  println!("quartic scalar mean mod {PRIME}={out}");
 }
}
